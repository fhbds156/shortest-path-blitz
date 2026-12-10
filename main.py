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
* Two forward engines, picked by the largest edge weight: Dial's algorithm
  with cyclic buckets (max weight <= 1024), where relaxing an edge is a
  list append instead of a heap push, and a packed-int binary-heap
  Dijkstra otherwise. Both stop as soon as a source's targets settle.
  In Dial, a relaxed edge's bucket index is (current bucket + weight),
  one conditional subtract, instead of a big-int modulo.
* Single-target sources use a guarded bidirectional Dijkstra instead:
  a forward search from the source and a backward search from the target
  on the reversed graph, alternating by frontier distance, stopping when
  the two frontier minima sum to at least the best path found through a
  node settled by both sides. On random graphs this settles roughly the
  square root of the nodes a one-way search would, so it is several times
  faster. It is guarded two ways, so a hostile shape cannot make it
  slower than a plain search by more than a bounded amount: the backward
  search is capped per source and by a global budget, and when either
  trips the search falls back to finishing the (already running) forward
  Dijkstra, which is exact on its own. The reversed graph is only built
  when at least three sources have exactly one distinct target, so cases
  that cannot benefit pay nothing for it.
* No-edge cases are answered directly without any search.
"""

import os
from heapq import heappush, heappop

MASK = 32767  # nodes are numbered 0 .. N-1, N <= 25000 < 2**15
BIDIR_MIN_SOURCES = 3    # build the reversed graph only if at least this
                         # many sources have exactly one distinct target
BIDIR_CAP = 2048         # backward settled nodes allowed per source
BIDIR_BUDGET = 100000    # backward settled nodes allowed in the whole run


def main():
    names = os.listdir("/input")
    name = names[0]
    stem = name[:-3] if name.endswith(".in") else os.path.splitext(name)[0]
    os.makedirs("/output", exist_ok=True)

    with open(os.path.join("/input", name), "rb") as f:
        nums = list(map(int, f.read().split()))
    n, m, q = nums[0], nums[1], nums[2]
    ans = [-1] * q
    eend = 3 + 3 * m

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

    n_single = 0
    for targets in by_src.values():
        if len(targets) == 1:
            n_single += 1
    use_bidir = n_single >= BIDIR_MIN_SOURCES

    adj = [[] for _ in range(n)]
    radj = [[] for _ in range(n)] if use_bidir else None
    us = nums[3:eend:3]
    vs = nums[4:eend:3]
    ws = nums[5:eend:3]
    maxw = max(ws) if ws else 0
    if use_bidir:
        for u, v, w in zip(us, vs, ws):
            adj[u].append((w << 15) | v)
            radj[v].append((w << 15) | u)
    else:
        for u, v, w in zip(us, vs, ws):
            adj[u].append((w << 15) | v)

    if m and by_src:
        dist = [0] * n
        stamp = [0] * n
        tstamp = [0] * n
        mark = 0
        push = heappush
        pop = heappop
        mask = MASK

        if use_bidir:
            dist_b = [0] * n
            stamp_b = [0] * n
            budget = [BIDIR_BUDGET]

            def bidir(s, t):
                # Guarded bidirectional Dijkstra for one (s, t) pair.
                # mark is the current source generation (set by the caller).
                # Returns the exact distance, or -1 if unreachable.
                dist[s] = 0
                stamp[s] = mark
                dist_b[t] = 0
                stamp_b[t] = mark
                hf = [s]
                hb = [t]
                best = None
                bs = 0
                while hf and hb:
                    while hf:
                        k = hf[0]
                        if dist[k & mask] == (k >> 15):
                            break
                        pop(hf)
                    while hb:
                        k = hb[0]
                        if dist_b[k & mask] == (k >> 15):
                            break
                        pop(hb)
                    if not hf or not hb:
                        break
                    tf = hf[0] >> 15
                    tb = hb[0] >> 15
                    if best is not None and tf + tb >= best:
                        return best
                    if tf <= tb:
                        k = pop(hf)
                        d = k >> 15
                        u = k & mask
                        if dist[u] != d:
                            continue
                        if u == t:
                            return d
                        if stamp_b[u] == mark:
                            cand = d + dist_b[u]
                            if best is None or cand < best:
                                best = cand
                        au = adj[u]
                        for e in au:
                            v = e & mask
                            nd = d + (e >> 15)
                            if stamp[v] != mark:
                                stamp[v] = mark
                            elif nd >= dist[v]:
                                continue
                            dist[v] = nd
                            push(hf, (nd << 15) | v)
                    else:
                        if bs >= BIDIR_CAP or budget[0] <= 0:
                            break  # abandon backward; finish forward-only
                        k = pop(hb)
                        d = k >> 15
                        u = k & mask
                        if dist_b[u] != d:
                            continue
                        bs += 1
                        budget[0] -= 1
                        if u == s:
                            return d
                        if stamp[u] == mark:
                            cand = d + dist[u]
                            if best is None or cand < best:
                                best = cand
                        au = radj[u]
                        for e in au:
                            v = e & mask
                            nd = d + (e >> 15)
                            if stamp_b[v] != mark:
                                stamp_b[v] = mark
                            elif nd >= dist_b[v]:
                                continue
                            dist_b[v] = nd
                            push(hb, (nd << 15) | v)
                # Forward-only completion: exact on its own. Reached when
                # a heap emptied, or the backward search was abandoned.
                while hf:
                    k = pop(hf)
                    d = k >> 15
                    u = k & mask
                    if dist[u] != d:
                        continue
                    if u == t:
                        return d
                    au = adj[u]
                    for e in au:
                        v = e & mask
                        nd = d + (e >> 15)
                        if stamp[v] != mark:
                            stamp[v] = mark
                        elif nd >= dist[v]:
                            continue
                        dist[v] = nd
                        push(hf, (nd << 15) | v)
                return -1

            def bidir_dial(s, t):
                # Guarded bidirectional Dial for one (s, t) pair, used
                # when max edge weight <= 1024. Both sides settle nodes
                # in nondecreasing distance order, so the same
                # meet-in-the-middle termination as bidir applies, and
                # the same backward caps guard it. A heap-based forward
                # search would cost more per node than Dial here, so the
                # forward side of a heap bidir would lose to plain Dial
                # on unreachable targets; this keeps the Dial per-node
                # cost on both sides.
                nb = maxw + 1
                fb = [None] * nb
                fd = [-1] * nb
                fb[0] = [s]
                fd[0] = 0
                fh = [(0, 0)]
                bb = [None] * nb
                bd = [-1] * nb
                bb[0] = [t]
                bd[0] = 0
                bhb = [(0, 0)]
                dist[s] = 0
                stamp[s] = mark
                dist_b[t] = 0
                stamp_b[t] = mark
                best = None
                bs = 0
                abandoned = False

                def cur(h, darr):
                    while h:
                        d, bi = h[0]
                        if darr[bi] == d:
                            return d
                        pop(h)
                    return None

                def drain_f():
                    nonlocal best
                    d, bi = pop(fh)
                    if fd[bi] != d:
                        return None  # stale bucket entry
                    b = fb[bi]
                    while b:
                        u = b.pop()
                        if dist[u] != d:
                            continue  # stale node entry
                        if u == t:
                            return d
                        if stamp_b[u] == mark:
                            cand = d + dist_b[u]
                            if best is None or cand < best:
                                best = cand
                        au = adj[u]
                        for e in au:
                            w = e >> 15
                            v = e & mask
                            nd = d + w
                            if stamp[v] != mark:
                                stamp[v] = mark
                            elif nd >= dist[v]:
                                continue
                            dist[v] = nd
                            j = bi + w
                            if j >= nb:
                                j -= nb
                            bj = fb[j]
                            if bj is None:
                                fb[j] = [v]
                                fd[j] = nd
                                push(fh, (nd, j))
                            else:
                                bj.append(v)
                    fd[bi] = -1
                    fb[bi] = None
                    return None

                def drain_b():
                    nonlocal best, bs, abandoned
                    d, bi = pop(bhb)
                    if bd[bi] != d:
                        return None  # stale bucket entry
                    b = bb[bi]
                    while b:
                        if bs >= BIDIR_CAP or budget[0] <= 0:
                            abandoned = True
                            break
                        u = b.pop()
                        if dist_b[u] != d:
                            continue  # stale node entry
                        bs += 1
                        budget[0] -= 1
                        if u == s:
                            return d
                        if stamp[u] == mark:
                            cand = d + dist[u]
                            if best is None or cand < best:
                                best = cand
                        au = radj[u]
                        for e in au:
                            w = e >> 15
                            v = e & mask
                            nd = d + w
                            if stamp_b[v] != mark:
                                stamp_b[v] = mark
                            elif nd >= dist_b[v]:
                                continue
                            dist_b[v] = nd
                            j = bi + w
                            if j >= nb:
                                j -= nb
                            bj = bb[j]
                            if bj is None:
                                bb[j] = [v]
                                bd[j] = nd
                                push(bhb, (nd, j))
                            else:
                                bj.append(v)
                    bd[bi] = -1
                    bb[bi] = None
                    return None

                while True:
                    tf = cur(fh, fd)
                    tb = cur(bhb, bd)
                    if tf is None or tb is None:
                        break
                    if best is not None and tf + tb >= best:
                        return best
                    if tf <= tb:
                        r = drain_f()
                        if r is not None:
                            return r
                    else:
                        if bs >= BIDIR_CAP or budget[0] <= 0:
                            break
                        r = drain_b()
                        if r is not None:
                            return r
                        if abandoned:
                            break
                # Forward-only Dial completion: exact on its own.
                while fh:
                    r = drain_f()
                    if r is not None:
                        return r
                return -1

        if maxw <= 1024:
            # Dial's algorithm: with max edge weight C, every distance
            # queued while the smallest is d lies in [d, d + C], so C + 1
            # cyclic buckets hold them all, and a bucket holds nodes of
            # exactly one distance. A small heap over the non-empty bucket
            # distances finds the next bucket; relaxing an edge is then a
            # list append instead of a heap push. Benchmarked faster than
            # the binary heap up to C = 1024, slower above it.
            nb = maxw + 1
            for s, targets in by_src.items():
                mark += 1
                if use_bidir and len(targets) == 1:
                    t = next(iter(targets))
                    d = bidir_dial(s, t)
                    for qi in targets[t]:
                        ans[qi] = d
                    continue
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
                            w = e >> 15
                            v = e & mask
                            nd = d + w
                            if stamp[v] != mark:
                                stamp[v] = mark
                            elif nd >= dist[v]:
                                continue
                            dist[v] = nd
                            j = bi + w
                            if j >= nb:
                                j -= nb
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
            for s, targets in by_src.items():
                mark += 1
                if use_bidir and len(targets) == 1:
                    t = next(iter(targets))
                    d = bidir(s, t)
                    for qi in targets[t]:
                        ans[qi] = d
                    continue
                for t in targets:
                    tstamp[t] = mark
                dist[s] = 0
                stamp[s] = mark
                heap = [s]  # (distance 0 << 15) | s
                remaining = len(targets)
                while heap:
                    k = pop(heap)
                    d = k >> 15
                    u = k & mask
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
                        v = e & mask
                        nd = d + (e >> 15)
                        if stamp[v] != mark:
                            stamp[v] = mark
                        elif nd >= dist[v]:
                            continue
                        dist[v] = nd
                        push(heap, (nd << 15) | v)

    with open(os.path.join("/output", stem + ".out"), "wb") as f:
        f.write("\n".join(map(str, ans)).encode())
        f.write(b"\n")


if __name__ == "__main__":
    main()
