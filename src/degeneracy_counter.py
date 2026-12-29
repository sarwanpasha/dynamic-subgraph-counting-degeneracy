"""
Dynamic Subgraph Counting Parameterized by Degeneracy.

Implements:
  1. DegeneracyCounter: Promise-model data structure (Theorem 1) maintaining exact
     non-induced counts of triangles, 2-paths, claws (K_{1,3}), 4-paths (P_4), paws,
     and 4-cliques (K_4), plus on-demand per-vertex triangle counts t_v, using the
     max-order Brodal-Fagerberg acyclic orientation cascade.
  2. AdaptiveDegeneracyCounter: No-promise adaptive data structure (Theorem 2) that
     removes the bounded-arboricity promise via Matula-Beck O(m) degeneracy peeling,
     explicit flip-budget abort-and-double, and scheduled epoch rebuilds for downward
     adaptation.
"""

from __future__ import annotations

import heapq
import math
from typing import Dict, List, Optional, Set, Tuple


def pair_key(u: int, v: int) -> Tuple[int, int]:
    return (u, v) if u < v else (v, u)


def triple_key(u: int, v: int, w: int) -> Tuple[int, int, int]:
    if u > v:
        u, v = v, u
    if v > w:
        v, w = w, v
    if u > v:
        u, v = v, u
    return (u, v, w)


def matula_beck_peeling(adj: List[Set[int]], active_vertices: Optional[Set[int]] = None) -> Tuple[int, List[int]]:
    """
    Exact linear-time O(m) degeneracy peeling (Matula & Beck, 1983) over non-isolated
    vertices. Returns (degeneracy, order) where order lists all non-isolated vertices
    in peeling order (earlier vertices precede later vertices in prec). Every vertex v
    has at most degeneracy neighbors appearing after v in order.
    """
    active = list(active_vertices) if active_vertices is not None else [v for v, nbrs in enumerate(adj) if nbrs]
    if not active:
        return 0, []

    max_deg = max(len(adj[v]) for v in active)
    buckets: List[Set[int]] = [set() for _ in range(max_deg + 1)]
    cur_deg: Dict[int, int] = {}
    for v in active:
        d = len(adj[v])
        cur_deg[v] = d
        buckets[d].add(v)

    order: List[int] = []
    removed: Set[int] = set()
    degeneracy = 0
    min_d = 1

    remaining = len(active)
    while remaining > 0:
        while min_d <= max_deg and not buckets[min_d]:
            min_d += 1
        v = buckets[min_d].pop()
        removed.add(v)
        order.append(v)
        remaining -= 1
        if min_d > degeneracy:
            degeneracy = min_d
        for u in adj[v]:
            if u not in removed:
                du = cur_deg[u]
                buckets[du].remove(u)
                du -= 1
                cur_deg[u] = du
                buckets[du].add(u)
                if du < min_d:
                    min_d = du

    return degeneracy, order


class DegeneracyCounter:
    """
    Promise-model dynamic subgraph counter (Theorem 1).

    Maintains exact non-induced counts of:
      - tri  : triangles (K_3)
      - p2   : 2-paths (P_3, 2-edge paths)
      - claw : claws (K_{1,3})
      - p4   : 4-paths (P_4, 3-edge paths)
      - paw  : paws (triangle + pendant edge)
      - k4   : 4-cliques (K_4)
    plus on-demand per-vertex triangle counts query_tv(v).
    """

    def __init__(self, n: int, threshold: Optional[int] = None) -> None:
        self.n = n
        self.threshold = threshold
        self.rank: Dict[int, int] = {v: v for v in range(n)}
        self.next_rank = n
        self.adj: List[Set[int]] = [set() for _ in range(n)]
        self.fwd: List[Set[int]] = [set() for _ in range(n)]
        self.deg: List[int] = [0] * n
        self.m = 0
        self.active: Set[int] = set()

        # Five sparse zero-pruned tables
        self.D: Dict[Tuple[int, int], int] = {}
        self.Dw: Dict[Tuple[int, int], int] = {}
        self.G: Dict[Tuple[int, int], int] = {}
        self.D3: Dict[Tuple[int, int, int], int] = {}
        self.T: List[int] = [0] * n

        # Triangle rank-role counters
        self.H: List[int] = [0] * n
        self.M: List[int] = [0] * n

        # Global non-induced counts
        self.tri = 0
        self.p2 = 0
        self.claw = 0
        self.p4 = 0
        self.paw = 0
        self.k4 = 0

        # Diagnostics
        self.total_flips = 0
        self.max_mid_cascade_outdeg = 0

    @staticmethod
    def _add(tbl: dict, key, delta: int) -> None:
        if delta == 0:
            return
        nv = tbl.get(key, 0) + delta
        if nv == 0:
            tbl.pop(key, None)
        else:
            tbl[key] = nv

    def prec(self, u: int, v: int) -> bool:
        return self.rank[u] < self.rank[v]

    def query_cod(self, u: int, v: int) -> int:
        if not self.prec(u, v):
            u, v = v, u
        adj_v = self.adj[v]
        s_hi = sum(1 for w in self.fwd[u] if w in adj_v)
        return s_hi + self.D.get(pair_key(u, v), 0)

    def query_sum_deg(self, u: int, v: int) -> int:
        if not self.prec(u, v):
            u, v = v, u
        adj_v = self.adj[v]
        deg = self.deg
        s_hi = sum(deg[w] for w in self.fwd[u] if w in adj_v)
        return s_hi + self.Dw.get(pair_key(u, v), 0)

    def query_L(self, v: int) -> int:
        fw = list(self.fwd[v])
        cnt = 0
        adj = self.adj
        for i in range(len(fw)):
            adja = adj[fw[i]]
            for j in range(i + 1, len(fw)):
                if fw[j] in adja:
                    cnt += 1
        return cnt

    def query_tv(self, v: int) -> int:
        return self.H[v] + self.M[v] + self.query_L(v)

    def counts(self) -> Dict[str, int]:
        return {
            "tri": self.tri,
            "p2": self.p2,
            "claw": self.claw,
            "p4": self.p4,
            "paw": self.paw,
            "k4": self.k4,
        }

    def _update_G_edge(self, p: int, q: int, sign: int) -> None:
        fwd_p = self.fwd[p]
        fwd_q = self.fwd[q]
        adj_q = self.adj[q]
        common_fw = [w for w in fwd_p if w in fwd_q]
        for i in range(len(common_fw)):
            ci = common_fw[i]
            for j in range(i + 1, len(common_fw)):
                self._add(self.G, pair_key(ci, common_fw[j]), sign)

        rank = self.rank
        rq = rank[q]
        for w in fwd_p:
            if w in adj_q and rank[w] < rq:
                adjw = self.adj[w]
                rw = rank[w]
                for z in fwd_p:
                    if z != q and z in adjw and rw < rank[z]:
                        self._add(self.G, pair_key(q, z), sign)

        D3 = self.D3
        for z in fwd_p:
            if z != q:
                val = D3.get(triple_key(p, q, z), 0)
                if val:
                    self._add(self.G, pair_key(q, z), sign * val)

    def _update_D3_edge(self, x: int, y: int, sign: int) -> None:
        fw = list(self.fwd[x])
        for i in range(len(fw)):
            fi = fw[i]
            for j in range(i + 1, len(fw)):
                self._add(self.D3, triple_key(y, fi, fw[j]), sign)

    def _update_roles_edge(self, x: int, y: int, sign: int) -> None:
        adj_y = self.adj[y]
        ry = self.rank[y]
        rank = self.rank
        for w in self.fwd[x]:
            if w in adj_y:
                if ry < rank[w]:
                    self.M[y] += sign
                    self.H[w] += sign
                else:
                    self.M[w] += sign
                    self.H[y] += sign
        dxy = self.D.get(pair_key(x, y), 0)
        self.M[x] += sign * dxy
        self.H[y] += sign * dxy

    def _delta_counts_for_absent_edge(self, x: int, y: int) -> Tuple[int, int, int, int, int, int]:
        dx, dy = self.deg[x], self.deg[y]
        cod = self.query_cod(x, y)
        sumdeg = self.query_sum_deg(x, y)
        tx = self.query_tv(x)
        ty = self.query_tv(y)

        d_tri = cod
        d_p2 = dx + dy
        d_claw = (dx * (dx - 1)) // 2 + (dy * (dy - 1)) // 2
        deg = self.deg
        Px = self.T[x] + sum(deg[w] for w in self.fwd[x]) - dx
        Py = self.T[y] + sum(deg[w] for w in self.fwd[y]) - dy
        d_p4 = dx * dy + Px + Py - 3 * cod
        d_paw = tx + ty + cod * (dx + dy - 4) + sumdeg

        adj_y = self.adj[y]
        s_hi = [w for w in self.fwd[x] if w in adj_y]
        term1 = 0
        adj = self.adj
        for i in range(len(s_hi)):
            adja = adj[s_hi[i]]
            for j in range(i + 1, len(s_hi)):
                if s_hi[j] in adja:
                    term1 += 1
        D3 = self.D3
        term2 = sum(D3.get(triple_key(x, y, q), 0) for q in s_hi)
        term3 = self.G.get(pair_key(x, y), 0)
        d_k4 = term1 + term2 + term3
        return d_tri, d_p2, d_claw, d_p4, d_paw, d_k4

    def _insert_fixed_order(self, u: int, v: int) -> Optional[int]:
        if v in self.adj[u] or u == v:
            return None
        for w in (u, v):
            if self.deg[w] == 0:
                self.active.add(w)
                self.rank[w] = self.next_rank
                self.next_rank += 1
        x, y = (u, v) if self.prec(u, v) else (v, u)

        d_tri, d_p2, d_claw, d_p4, d_paw, d_k4 = self._delta_counts_for_absent_edge(x, y)
        self.tri += d_tri
        self.p2 += d_p2
        self.claw += d_claw
        self.p4 += d_p4
        self.paw += d_paw
        self.k4 += d_k4

        self._update_G_edge(x, y, +1)
        self._update_D3_edge(x, y, +1)
        self._update_roles_edge(x, y, +1)

        self.deg[x] += 1
        self.deg[y] += 1
        dx_post = self.deg[x]

        for v_end in (x, y):
            fw = list(self.fwd[v_end])
            for a in fw:
                self.T[a] += 1
            for i in range(len(fw)):
                fi = fw[i]
                for j in range(i + 1, len(fw)):
                    self._add(self.Dw, pair_key(fi, fw[j]), +1)

        for w in self.fwd[x]:
            self._add(self.D, pair_key(y, w), +1)
            self._add(self.Dw, pair_key(y, w), dx_post)
        self.T[y] += dx_post

        self.adj[x].add(y)
        self.adj[y].add(x)
        self.fwd[x].add(y)
        self.m += 1
        return x

    def insert_edge(self, u: int, v: int) -> None:
        x = self._insert_fixed_order(u, v)
        if x is not None and self.threshold is not None and len(self.fwd[x]) > self.threshold:
            self._restore_invariant(x)

    def delete_edge(self, u: int, v: int) -> bool:
        if v not in self.adj[u]:
            return False
        x, y = (u, v) if self.prec(u, v) else (v, u)

        self.adj[x].remove(y)
        self.adj[y].remove(x)
        self.fwd[x].remove(y)
        self.m -= 1

        dx_pre = self.deg[x]
        for w in self.fwd[x]:
            self._add(self.D, pair_key(y, w), -1)
            self._add(self.Dw, pair_key(y, w), -dx_pre)
        self.T[y] -= dx_pre

        for v_end in (x, y):
            fw = list(self.fwd[v_end])
            for a in fw:
                self.T[a] -= 1
            for i in range(len(fw)):
                fi = fw[i]
                for j in range(i + 1, len(fw)):
                    self._add(self.Dw, pair_key(fi, fw[j]), -1)

        self.deg[x] -= 1
        self.deg[y] -= 1
        if self.deg[x] == 0:
            self.active.discard(x)
        if self.deg[y] == 0:
            self.active.discard(y)

        self._update_roles_edge(x, y, -1)
        self._update_D3_edge(x, y, -1)
        self._update_G_edge(x, y, -1)

        d_tri, d_p2, d_claw, d_p4, d_paw, d_k4 = self._delta_counts_for_absent_edge(x, y)
        self.tri -= d_tri
        self.p2 -= d_p2
        self.claw -= d_claw
        self.p4 -= d_p4
        self.paw -= d_paw
        self.k4 -= d_k4
        return True

    def flip_adjacent_pair(self, a: int, b: int) -> None:
        assert self.prec(a, b) and b in self.fwd[a]
        self.total_flips += 1

        D3 = self.D3
        for z in self.fwd[a]:
            if z != b:
                val = D3.get(triple_key(a, b, z), 0)
                if val:
                    self._add(self.G, pair_key(b, z), -val)

        d_ab = self.D.get(pair_key(a, b), 0)
        self.M[a] -= d_ab
        self.H[b] -= d_ab
        self.M[b] += d_ab
        self.H[a] += d_ab
        adj_a = self.adj[a]
        after_both = sum(1 for w in self.fwd[b] if w in adj_a)
        self.M[b] -= after_both
        self.M[a] += after_both

        fw_a_other = [v for v in self.fwd[a] if v != b]
        da, db = self.deg[a], self.deg[b]
        for v in fw_a_other:
            self._add(self.D, pair_key(b, v), -1)
            self._add(self.Dw, pair_key(b, v), -da)
        for i in range(len(fw_a_other)):
            fi = fw_a_other[i]
            for j in range(i + 1, len(fw_a_other)):
                self._add(self.D3, triple_key(b, fi, fw_a_other[j]), -1)
        self.T[b] -= da

        self.fwd[a].remove(b)
        self.fwd[b].add(a)

        fw_b_other = [v for v in self.fwd[b] if v != a]
        for v in fw_b_other:
            self._add(self.D, pair_key(a, v), +1)
            self._add(self.Dw, pair_key(a, v), +db)
        for i in range(len(fw_b_other)):
            fi = fw_b_other[i]
            for j in range(i + 1, len(fw_b_other)):
                self._add(self.D3, triple_key(a, fi, fw_b_other[j]), +1)
        self.T[a] += db

        for z in fw_b_other:
            val = D3.get(triple_key(b, a, z), 0)
            if val:
                self._add(self.G, pair_key(a, z), +val)

    def _restore_invariant(self, start_u: int, flip_limit: Optional[int] = None,
                           flips_so_far: int = 0) -> Tuple[bool, int]:
        in_Q: Set[int] = {start_u}
        Q: List[Tuple[int, int]] = [(-self.rank[start_u], start_u)]
        flips_done = 0

        while Q:
            neg_r, u = heapq.heappop(Q)
            if u not in in_Q or self.rank[u] != -neg_r:
                continue
            in_Q.remove(u)
            if len(self.fwd[u]) <= self.threshold:
                continue

            cur_deg_u = len(self.fwd[u])
            if cur_deg_u > self.max_mid_cascade_outdeg:
                self.max_mid_cascade_outdeg = cur_deg_u
            assert cur_deg_u <= self.threshold + 1, (
                f"Mid-cascade blowup: {cur_deg_u} > {self.threshold + 1}"
            )

            targets = sorted(self.fwd[u], key=lambda w: self.rank[w])
            if flip_limit is not None and flips_so_far + flips_done + len(targets) > flip_limit:
                return False, flips_done

            for w in targets:
                self.flip_adjacent_pair(u, w)
                flips_done += 1
                if len(self.fwd[w]) > self.threshold and w not in in_Q:
                    in_Q.add(w)
                    heapq.heappush(Q, (-self.rank[w], w))

            self.rank[u] = self.next_rank
            self.next_rank += 1

        return True, flips_done


class AdaptiveDegeneracyCounter(DegeneracyCounter):
    """
    No-promise adaptive dynamic subgraph counter (Theorem 2).

    Removes the bounded-arboricity promise using:
      - Threshold Delta^+ = 6 * c_hat (power-of-two guess c_hat)
      - Explicit phase flip budget B(I) = 3 * I * (1 + floor(log2 n))
      - Abort-and-double rebuild when flips exceed B(I)
      - Scheduled Matula-Beck O(m) epoch rebuild after floor(m_0 / 2) deletions
        for downward adaptation when the graph becomes sparse.
    """

    def __init__(self, n: int) -> None:
        self.c_hat = 1
        super().__init__(n, threshold=6 * self.c_hat)
        self.log2_n = max(1, int(math.log2(max(2, n))))
        self.ins_in_phase = 0
        self.flips_in_phase = 0
        self.del_in_epoch = 0
        self.m_epoch_start = 0

        self.abort_rebuilds = 0
        self.scheduled_rebuilds = 0

    @staticmethod
    def _next_power_of_two(x: int) -> int:
        if x <= 1:
            return 1
        return 1 << (x - 1).bit_length()

    def _rebuild_from_adj(self, abort_double: bool) -> None:
        alpha_cur, order = matula_beck_peeling(self.adj, active_vertices=self.active)
        p2_alpha = self._next_power_of_two(alpha_cur)

        if abort_double:
            self.abort_rebuilds += 1
            self.c_hat = max(2 * self.c_hat, p2_alpha)
        else:
            self.scheduled_rebuilds += 1
            self.c_hat = p2_alpha
        self.del_in_epoch = 0
        self.m_epoch_start = self.m

        self.threshold = 6 * self.c_hat
        self.ins_in_phase = 0
        self.flips_in_phase = 0

        # Relabel ONLY non-isolated vertices V^+ in O(|V^+|) = O(m) time.
        # Isolated vertices already have deg=0, empty fwd, and T=H=M=0, and
        # receive fresh ranks lazily if they later gain an incident edge.
        r = 0
        for v in order:
            self.rank[v] = r
            r += 1
        self.next_rank = r

        rank = self.rank
        adj = self.adj
        for v in order:
            self.deg[v] = len(adj[v])
            rv = rank[v]
            self.fwd[v] = {u for u in adj[v] if rv < rank[u]}
            self.T[v] = 0
            self.H[v] = 0
            self.M[v] = 0

        self.D.clear()
        self.Dw.clear()
        self.G.clear()
        self.D3.clear()

        deg = self.deg
        for w in order:
            dw = deg[w]
            fw = list(self.fwd[w])
            k = len(fw)
            for i in range(k):
                u = fw[i]
                self.T[u] += dw
                for j in range(i + 1, k):
                    v = fw[j]
                    pk = pair_key(u, v)
                    self.D[pk] = self.D.get(pk, 0) + 1
                    self.Dw[pk] = self.Dw.get(pk, 0) + dw
                    for l in range(j + 1, k):
                        tk = triple_key(u, v, fw[l])
                        self.D3[tk] = self.D3.get(tk, 0) + 1

        tri = 0
        k4 = 0
        tv: Dict[int, int] = {v: 0 for v in order}
        for a in order:
            fw_a = list(self.fwd[a])
            k = len(fw_a)
            for i in range(k):
                b = fw_a[i]
                adj_b = adj[b]
                fwd_b = self.fwd[b]
                common_fw = [u for u in fw_a if u in fwd_b]
                cf_len = len(common_fw)
                for p_idx in range(cf_len):
                    u = common_fw[p_idx]
                    for q_idx in range(p_idx + 1, cf_len):
                        pk = pair_key(u, common_fw[q_idx])
                        self.G[pk] = self.G.get(pk, 0) + 1
                for j in range(i + 1, k):
                    c = fw_a[j]
                    if c in adj_b:
                        tri += 1
                        tv[a] += 1
                        tv[b] += 1
                        tv[c] += 1
                        if rank[b] < rank[c]:
                            self.M[b] += 1
                            self.H[c] += 1
                        else:
                            self.M[c] += 1
                            self.H[b] += 1
                        adj_c = adj[c]
                        for l in range(j + 1, k):
                            d = fw_a[l]
                            if d in adj_b and d in adj_c:
                                k4 += 1

        self.tri = tri
        self.k4 = k4
        self.p2 = sum(deg[v] * (deg[v] - 1) // 2 for v in order)
        self.claw = sum(deg[v] * (deg[v] - 1) * (deg[v] - 2) // 6 for v in order)
        edge_deg_sum = 0
        for u in order:
            du1 = deg[u] - 1
            for v in self.fwd[u]:
                edge_deg_sum += du1 * (deg[v] - 1)
        self.p4 = edge_deg_sum - 3 * tri
        self.paw = sum(tv[v] * (deg[v] - 2) for v in order)

    def insert_edge(self, u: int, v: int) -> None:
        x = self._insert_fixed_order(u, v)
        if x is None:
            return
        self.ins_in_phase += 1
        if len(self.fwd[x]) > self.threshold:
            flip_limit = 3 * self.ins_in_phase * (1 + self.log2_n)
            ok, done = self._restore_invariant(x, flip_limit=flip_limit,
                                               flips_so_far=self.flips_in_phase)
            self.flips_in_phase += done
            if not ok:
                self._rebuild_from_adj(abort_double=True)

    def delete_edge(self, u: int, v: int) -> bool:
        removed = super().delete_edge(u, v)
        if not removed:
            return False
        self.del_in_epoch += 1
        if (self.m_epoch_start >= 2 and self.del_in_epoch >= self.m_epoch_start // 2) or (self.m_epoch_start == 1 and self.del_in_epoch >= 1):
            self._rebuild_from_adj(abort_double=False)
        return True
