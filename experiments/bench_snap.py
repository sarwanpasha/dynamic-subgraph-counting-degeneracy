#!/usr/bin/env python3
"""
Reproducible end-to-end benchmark for AdaptiveDegeneracyCounter (all 6 patterns:
tri, P2, claw, P4, paw, K4 + per-vertex t_v) on real-world SNAP graphs.

Protocol (deterministic given --seed, default 42):
  1. Download and canonicalize undirected simple graph (self-loops/duplicates removed).
  2. Build AdaptiveDegeneracyCounter from empty graph via a seeded random permutation
     of all m edges. Record mean build time (us/ins), flips, abort-rebuilds, final c_hat,
     and maximum observed out-degree during/after build.
  3. Steady-state dynamic stream: delete K=2000 sampled edges, then re-insert them.
  4. Downward-adaptation phase: delete 75% of all edges in seeded random order, recording
     scheduled rebuilds and final adapted c_hat_down.

Downloads datasets on demand from https://snap.stanford.edu/data/ into ./data/.
"""

import argparse
import gzip
import os
import random
import sys
import time
import urllib.request

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src.degeneracy_counter import AdaptiveDegeneracyCounter, matula_beck_peeling

DATASETS = [
    ("p2p-Gnutella08", "https://snap.stanford.edu/data/p2p-Gnutella08.txt.gz"),
    ("as20000102", "https://snap.stanford.edu/data/as20000102.txt.gz"),
    ("oregon1_010331", "https://snap.stanford.edu/data/oregon1_010331.txt.gz"),
    ("ca-GrQc", "https://snap.stanford.edu/data/ca-GrQc.txt.gz"),
    ("ca-HepTh", "https://snap.stanford.edu/data/ca-HepTh.txt.gz"),
    ("ca-CondMat", "https://snap.stanford.edu/data/ca-CondMat.txt.gz"),
]


def load_snap_graph(name: str, url: str, data_dir: str):
    os.makedirs(data_dir, exist_ok=True)
    gz_path = os.path.join(data_dir, f"{name}.txt.gz")
    if not os.path.exists(gz_path):
        print(f"Downloading {name} from {url} ...", flush=True)
        urllib.request.urlretrieve(url, gz_path)

    vmap = {}
    edges = set()
    with gzip.open(gz_path, "rt", encoding="utf-8", errors="ignore") as f:
        for line in f:
            if not line or line[0] == "#":
                continue
            parts = line.split()
            if len(parts) < 2:
                continue
            u_raw, v_raw = parts[0], parts[1]
            if u_raw == v_raw:
                continue
            u = vmap.setdefault(u_raw, len(vmap))
            v = vmap.setdefault(v_raw, len(vmap))
            if u > v:
                u, v = v, u
            edges.add((u, v))
    n = len(vmap)
    return n, list(edges)


def compute_h_index(adj):
    degs = sorted((len(s) for s in adj), reverse=True)
    h = 0
    for i, d in enumerate(degs, 1):
        if d >= i:
            h = i
        else:
            break
    return h


def bench_graph(name: str, url: str, data_dir: str, seed: int = 42, num_dyn_ops: int = 2000):
    n, edges = load_snap_graph(name, url, data_dir)
    m = len(edges)
    adj = [set() for _ in range(n)]
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)
    alpha, _ = matula_beck_peeling(adj)
    h = compute_h_index(adj)

    # 1. Build adaptive counter via seeded random-order insertions from empty graph
    rng = random.Random(seed)
    perm_edges = list(edges)
    rng.shuffle(perm_edges)

    ds = AdaptiveDegeneracyCounter(n)
    t0 = time.perf_counter()
    for u, v in perm_edges:
        ds.insert_edge(u, v)
    t_build = time.perf_counter() - t0
    build_us = (t_build / m) * 1e6
    max_fwd_after_build = max((len(ds.fwd[v]) for v in ds.active), default=0)
    c_hat_build = ds.c_hat
    aborts_build = ds.abort_rebuilds
    tri_val, k4_val, paw_val = ds.tri, ds.k4, ds.paw

    # 2. Steady-state delete/re-insert stream
    sample_idx = rng.sample(range(m), min(num_dyn_ops, m))
    t1 = time.perf_counter()
    for idx in sample_idx:
        u, v = perm_edges[idx]
        ds.delete_edge(u, v)
    t_del = time.perf_counter() - t1

    t2 = time.perf_counter()
    for idx in sample_idx:
        u, v = perm_edges[idx]
        ds.insert_edge(u, v)
    t_ins = time.perf_counter() - t2

    del_us = (t_del / len(sample_idx)) * 1e6
    ins_us = (t_ins / len(sample_idx)) * 1e6

    # 3. Downward-adaptation phase: delete 75% of edges
    del_order = list(perm_edges)
    rng.shuffle(del_order)
    n_drop = (3 * m) // 4
    sched_before = ds.scheduled_rebuilds
    for u, v in del_order[:n_drop]:
        ds.delete_edge(u, v)
    sched_down = ds.scheduled_rebuilds - sched_before
    c_hat_down = ds.c_hat

    return {
        "name": name,
        "n": n,
        "m": m,
        "alpha": alpha,
        "h": h,
        "c_hat": c_hat_build,
        "c_hat_down": c_hat_down,
        "max_fwd": max_fwd_after_build,
        "build_us": build_us,
        "ins_us": ins_us,
        "del_us": del_us,
        "flips": ds.total_flips,
        "aborts": aborts_build,
        "scheds": sched_down,
        "tri": tri_val,
        "k4": k4_val,
        "paw": paw_val,
    }


def main():
    parser = argparse.ArgumentParser(description="Reproducible SNAP benchmark for AdaptiveDegeneracyCounter")
    parser.add_argument("--seed", type=int, default=42, help="Random seed (default: 42)")
    parser.add_argument("--dyn-ops", type=int, default=2000, help="Steady-state delete/re-insert ops (default: 2000)")
    args = parser.parse_args()

    data_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
    print(f"Protocol: seed={args.seed}, steady_state_ops={args.dyn_ops}, downward_drop=75%")
    print(
        f"{'Graph':<16} {'n':>7} {'m':>7} {'a':>3} {'h':>4} {'c^':>3} {'c^dn':>4} {'maxF':>4} "
        f"{'build(us)':>9} {'ins(us)':>8} {'del(us)':>8} {'abr':>3} {'sch':>3} {'K4':>10}"
    )
    print("-" * 108)
    for name, url in DATASETS:
        r = bench_graph(name, url, data_dir, seed=args.seed, num_dyn_ops=args.dyn_ops)
        print(
            f"{r['name']:<16} {r['n']:>7} {r['m']:>7} {r['alpha']:>3} {r['h']:>4} {r['c_hat']:>3} "
            f"{r['c_hat_down']:>4} {r['max_fwd']:>4} {r['build_us']:>9.1f} {r['ins_us']:>8.1f} "
            f"{r['del_us']:>8.1f} {r['aborts']:>3} {r['scheds']:>3} {r['k4']:>10}"
        )


if __name__ == "__main__":
    main()
