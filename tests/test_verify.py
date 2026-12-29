"""
Brute-force verification suite for DegeneracyCounter (Theorem 1)
and AdaptiveDegeneracyCounter (Theorem 2).
"""

import os
import random
import sys
import time
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src.degeneracy_counter import (
    AdaptiveDegeneracyCounter,
    DegeneracyCounter,
    matula_beck_peeling,
    pair_key,
    triple_key,
)


def brute_force_check(ds: DegeneracyCounter) -> None:
    n = ds.n
    adj = ds.adj
    rank = ds.rank
    for u in range(n):
        exp_fw = {v for v in adj[u] if rank[u] < rank[v]}
        assert ds.fwd[u] == exp_fw, f"fwd mismatch at {u}"
        assert ds.deg[u] == len(adj[u]), f"deg mismatch at {u}"
        if ds.threshold is not None:
            assert len(ds.fwd[u]) <= ds.threshold, (
                f"outdeg {len(ds.fwd[u])} > threshold {ds.threshold}"
            )

    p2 = sum(len(adj[v]) * (len(adj[v]) - 1) // 2 for v in range(n))
    claw = sum(len(adj[v]) * (len(adj[v]) - 1) * (len(adj[v]) - 2) // 6 for v in range(n))
    tri = 0
    tv = [0] * n
    for a in range(n):
        for b in range(a + 1, n):
            if b not in adj[a]:
                continue
            for c in range(b + 1, n):
                if c in adj[a] and c in adj[b]:
                    tri += 1
                    tv[a] += 1
                    tv[b] += 1
                    tv[c] += 1
    p4 = sum(
        (len(adj[u]) - 1) * (len(adj[v]) - 1)
        for u in range(n)
        for v in adj[u]
        if u < v
    ) - 3 * tri
    paw = sum(tv[v] * (len(adj[v]) - 2) for v in range(n))
    k4 = 0
    for a in range(n):
        for b in range(a + 1, n):
            if b not in adj[a]:
                continue
            for c in range(b + 1, n):
                if c not in adj[a] or c not in adj[b]:
                    continue
                for d in range(c + 1, n):
                    if d in adj[a] and d in adj[b] and d in adj[c]:
                        k4 += 1

    assert ds.tri == tri, f"tri {ds.tri} != {tri}"
    assert ds.p2 == p2, f"p2 {ds.p2} != {p2}"
    assert ds.claw == claw, f"claw {ds.claw} != {claw}"
    assert ds.p4 == p4, f"p4 {ds.p4} != {p4}"
    assert ds.paw == paw, f"paw {ds.paw} != {paw}"
    assert ds.k4 == k4, f"k4 {ds.k4} != {k4}"

    for v in range(n):
        exp_T = sum(len(adj[w]) for w in adj[v] if rank[w] < rank[v])
        assert ds.T[v] == exp_T, f"T[{v}] {ds.T[v]} != {exp_T}"
        assert ds.query_tv(v) == tv[v], f"tv[{v}] {ds.query_tv(v)} != {tv[v]}"

    exp_D, exp_Dw, exp_G, exp_D3 = (
        defaultdict(int),
        defaultdict(int),
        defaultdict(int),
        defaultdict(int),
    )
    for w in range(n):
        fw = list(ds.fwd[w])
        dw = len(adj[w])
        for i in range(len(fw)):
            for j in range(i + 1, len(fw)):
                pk = pair_key(fw[i], fw[j])
                exp_D[pk] += 1
                exp_Dw[pk] += dw
                for k in range(j + 1, len(fw)):
                    exp_D3[triple_key(fw[i], fw[j], fw[k])] += 1
    for a in range(n):
        for b in adj[a]:
            if a < b:
                common_fw = [u for u in ds.fwd[a] if u in ds.fwd[b]]
                for i in range(len(common_fw)):
                    for j in range(i + 1, len(common_fw)):
                        exp_G[pair_key(common_fw[i], common_fw[j])] += 1
    assert ds.D == dict(exp_D), "D mismatch"
    assert ds.Dw == dict(exp_Dw), "Dw mismatch"
    assert ds.G == dict(exp_G), "G mismatch"
    assert ds.D3 == dict(exp_D3), "D3 mismatch"


def test_promise_model_random_and_adversarial():
    rng = random.Random(20261229)
    total_ops = 0
    total_flips = 0

    for n, thresh, ops in [(10, 4, 250), (14, 5, 250), (12, 3, 250)]:
        for _ in range(5):
            ds = DegeneracyCounter(n, threshold=thresh)
            edges = set()
            for step in range(ops):
                if not edges or (len(edges) < n * thresh // 2 and rng.random() < 0.65):
                    u, v = rng.sample(range(n), 2)
                    e = pair_key(u, v)
                    if e not in edges:
                        ds.insert_edge(u, v)
                        edges.add(e)
                        total_ops += 1
                else:
                    e = rng.choice(list(edges))
                    ds.delete_edge(e[0], e[1])
                    edges.remove(e)
                    total_ops += 1
                if step % 15 == 0 or step == ops - 1:
                    brute_force_check(ds)
            total_flips += ds.total_flips

    # Adversarial reversed k-tree cascades
    for k in (2, 3, 4):
        n = 16
        ds = DegeneracyCounter(n, threshold=k)
        for v in range(n):
            ds.rank[v] = n - 1 - v
        for v in range(k, n):
            for u in range(v - k, v):
                ds.insert_edge(u, v)
                total_ops += 1
                brute_force_check(ds)
        total_flips += ds.total_flips

    assert total_flips > 0
    return total_ops, total_flips


def test_adaptive_upward_and_downward():
    """
    Tests AdaptiveDegeneracyCounter (Theorem 2) without any promise on alpha:
      Phase 1: Insert K_16 (degeneracy 15) starting from c_hat = 1 -> forces upward
               abort-and-double rebuilds.
      Phase 2: Delete almost all edges leaving a sparse forest (degeneracy 1) ->
               forces scheduled downward epoch rebuilds reducing c_hat back to 1.
      Phase 3: Random mixed insert/delete stress with varying density.
    """
    rng = random.Random(20261230)
    n = 18
    ds = AdaptiveDegeneracyCounter(n)
    total_ops = 0

    # Phase 1: Grow K_16 (120 edges, degeneracy 15) from c_hat = 1
    clique_edges = [(u, v) for u in range(16) for v in range(u + 1, 16)]
    rng.shuffle(clique_edges)
    for idx, (u, v) in enumerate(clique_edges):
        ds.insert_edge(u, v)
        total_ops += 1
        if idx % 10 == 0 or idx == len(clique_edges) - 1:
            brute_force_check(ds)

    assert ds.abort_rebuilds >= 1, "Expected upward abort-and-double rebuild on K_16"
    assert ds.c_hat >= 2, f"Expected c_hat to grow, got {ds.c_hat}"
    peak_c_hat = ds.c_hat

    # Phase 2: Delete all edges except a spanning tree (0-1-2-...-15)
    tree_edges = {(i, i + 1) for i in range(15)}
    to_delete = [e for e in clique_edges if pair_key(*e) not in tree_edges]
    rng.shuffle(to_delete)
    # Also ensure an epoch start is recorded if none yet by checking after deletions
    # Wait: if no scheduled rebuild happened yet, m_epoch_start is 0! Let's check!
    for idx, (u, v) in enumerate(to_delete):
        ds.delete_edge(u, v)
        total_ops += 1
        if idx % 15 == 0 or idx == len(to_delete) - 1:
            brute_force_check(ds)

    assert ds.scheduled_rebuilds >= 1, "Expected scheduled downward rebuild after shrinking K_16 to a tree"
    assert ds.c_hat <= 2 and ds.c_hat < peak_c_hat, f"Expected c_hat to shrink from {peak_c_hat}, got {ds.c_hat}"

    # Phase 3: Mixed density waves (grow K_14, shrink to tree, grow K_12, shrink)
    for wave in range(3):
        k = 14 - 2 * wave
        wave_edges = [(u, v) for u in range(k) for v in range(u + 1, k)]
        rng.shuffle(wave_edges)
        for u, v in wave_edges:
            if v not in ds.adj[u]:
                ds.insert_edge(u, v)
                total_ops += 1
        brute_force_check(ds)
        cur_edges = [pair_key(u, v) for u in range(n) for v in ds.adj[u] if u < v]
        rng.shuffle(cur_edges)
        for u, v in cur_edges[: int(0.85 * len(cur_edges))]:
            ds.delete_edge(u, v)
            total_ops += 1
        brute_force_check(ds)

    return total_ops, ds.abort_rebuilds, ds.scheduled_rebuilds, ds.total_flips, peak_c_hat


if __name__ == "__main__":
    t0 = time.perf_counter()
    ops1, flips1 = test_promise_model_random_and_adversarial()
    ops2, aborts, scheds, flips2, peak_c = test_adaptive_upward_and_downward()
    dt = time.perf_counter() - t0
    print(f"Promise model:  {ops1} ops, {flips1} flips -> 0 mismatches")
    print(
        f"Adaptive model: {ops2} ops, {flips2} flips, "
        f"{aborts} abort-rebuilds, {scheds} scheduled-rebuilds, peak c_hat={peak_c} -> 0 mismatches"
    )
    print(f"All brute-force checks passed in {dt:.2f}s.")


import unittest


class TestDegeneracySubgraphCounting(unittest.TestCase):
    def test_promise_model(self):
        ops, flips = test_promise_model_random_and_adversarial()
        self.assertGreater(ops, 0)
        self.assertGreater(flips, 0)

    def test_adaptive_model(self):
        ops, aborts, scheds, flips, peak_c = test_adaptive_upward_and_downward()
        self.assertGreater(ops, 0)
        self.assertGreaterEqual(aborts, 1)
        self.assertGreaterEqual(scheds, 1)
        self.assertGreater(peak_c, 1)

    def test_edge_cases(self):
        test_edge_cases_alpha0_alpha1_m0_1()

    def test_isolated_vertices(self):
        test_isolated_vertices_rebuild()

    def test_multi_abort_downward(self):
        aborts, scheds, peak_c = test_multi_abort_and_downward()
        self.assertGreaterEqual(aborts, 1)
        self.assertGreaterEqual(scheds, 2)
        self.assertGreaterEqual(peak_c, 8)


def test_edge_cases_alpha0_alpha1_m0_1():
    """Verify alpha=0 (empty), alpha=1 (tree/star), and m0=1 scheduled rebuild edge cases."""
    ds = AdaptiveDegeneracyCounter(n=10)
    brute_force_check(ds)
    assert ds.counts() == {"tri": 0, "p2": 0, "claw": 0, "p4": 0, "paw": 0, "k4": 0}
    for v in range(10):
        assert ds.query_tv(v) == 0

    # Build a star (alpha = 1)
    for leaf in range(1, 9):
        ds.insert_edge(0, leaf)
        brute_force_check(ds)
    # Delete down to 1 edge, force scheduled rebuild on m0=1 -> 0
    for leaf in range(1, 8):
        ds.delete_edge(0, leaf)
        brute_force_check(ds)
    ds.m_epoch_start = 1
    ds.del_in_epoch = 0
    prev_sched = ds.scheduled_rebuilds
    ds.delete_edge(0, 8)
    assert ds.scheduled_rebuilds == prev_sched + 1
    assert ds.c_hat == 1
    brute_force_check(ds)
    # Re-insert after empty
    ds.insert_edge(2, 3)
    ds.insert_edge(3, 4)
    ds.insert_edge(2, 4)
    brute_force_check(ds)
    assert ds.tri == 1


def test_isolated_vertices_rebuild():
    """Verify O(m)-time V^+ rebuild with n >> m isolated vertices and 0 mismatches."""
    n = 20000
    ds = AdaptiveDegeneracyCounter(n=n)
    # Insert K_10 on vertices {0..9} -> triggers abort-and-double rebuilds
    for i in range(10):
        for j in range(i + 1, 10):
            ds.insert_edge(i, j)
    assert ds.tri == 120   # C(10, 3)
    assert ds.k4 == 210    # C(10, 4)
    assert ds.abort_rebuilds >= 1
    assert len(ds.active) == 10
    # Verify isolated vertices have 0 triangles and are not in active
    assert ds.query_tv(19999) == 0
    assert 19999 not in ds.active
    # Delete all edges -> triggers scheduled downward rebuilds
    for i in range(10):
        for j in range(i + 1, 10):
            ds.delete_edge(i, j)
    assert ds.m == 0
    assert len(ds.active) == 0
    assert ds.tri == 0 and ds.k4 == 0 and ds.paw == 0 and ds.p4 == 0
    assert ds.scheduled_rebuilds >= 1
    assert ds.c_hat == 1


def test_multi_abort_and_downward():
    """Exercise multiple abort-and-double rebuilds followed by downward epoch adaptation."""
    ds = AdaptiveDegeneracyCounter(n=36)
    edges = []
    # Stage 1: K_10 triggers first abort (c_hat: 1 -> 4 or 8)
    # Stage 2: K_32 forces out-degree > 24/48 (triggers second abort if needed, c_hat >= 16)
    # Use a 2-stage progression that forces at least 2 abort-and-double rebuilds:
    # Insert stars/cliques in reverse rank order to force cascades early
    for k in (8, 32):
        for i in range(k):
            for j in range(i + 1, k):
                if j not in ds.adj[i]:
                    ds.insert_edge(i, j)
                    edges.append((i, j))
    # Verify exact K_32 counts: C(32,3)=4960, C(32,4)=35960
    assert ds.tri == 4960
    assert ds.k4 == 35960
    peak_c = ds.c_hat
    assert peak_c >= 8
    assert ds.abort_rebuilds >= 1
    # Delete all but a path of 10 edges -> scheduled rebuilds adapt c_hat back down to 1
    keep = {(i, i + 1) for i in range(4)}
    for u, v in edges:
        if (u, v) not in keep:
            ds.delete_edge(u, v)
    brute_force_check(ds)
    assert ds.scheduled_rebuilds >= 2
    assert ds.c_hat == 1
    return ds.abort_rebuilds, ds.scheduled_rebuilds, peak_c
