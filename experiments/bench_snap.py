#!/usr/bin/env python3
"""
Reproducible benchmark for AdaptiveDegeneracyCounter (all 6 patterns: tri, P2,
claw, P4, paw, K4 + per-vertex t_v) on real-world SNAP graphs.

Downloads datasets on demand from https://snap.stanford.edu/data/ into ./data/.
"""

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


def bench_graph(name: str, url: str, data_dir: str, num_dyn_ops: int = 2000):
    n, edges = load_snap_graph(name, url, data_dir)
    m = len(edges)
    adj = [set() for _ in range(n)]
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)
    alpha, _ = matula_beck_peeling(adj)
    h = compute_h_index(adj)

    # 1. Build adaptive counter via random-order edge insertions from empty graph
    rng = random.Random(42)
    perm_edges = list(edges)
    rng.shuffle(perm_edges)

    ds = AdaptiveDegeneracyCounter(n)
    t0 = time.perf_counter()
    for u, v in perm_edges:
        ds.insert_edge(u, v)
    t_build = time.perf_counter() - t0
    build_us = (t_build / m) * 1e6

    # 2. Mixed steady-state delete/re-insert stream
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

    return {
        "name": name,
        "n": n,
        "m": m,
        "alpha": alpha,
        "h": h,
        "c_hat": ds.c_hat,
        "build_us": build_us,
        "ins_us": ins_us,
        "del_us": del_us,
        "flips": ds.total_flips,
        "aborts": ds.abort_rebuilds,
        "scheds": ds.scheduled_rebuilds,
        "tri": ds.tri,
        "k4": ds.k4,
        "paw": ds.paw,
    }


def main():
    data_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
    print(
        f"{'Graph':<16} {'n':>7} {'m':>7} {'a':>3} {'h':>4} {'c^':>3} "
        f"{'build(us)':>9} {'ins(us)':>8} {'del(us)':>8} {'flips':>7} {'abr':>3} "
        f"{'tri':>8} {'K4':>9}"
    )
    print("-" * 106)
    for name, url in DATASETS:
        r = bench_graph(name, url, data_dir)
        print(
            f"{r['name']:<16} {r['n']:>7} {r['m']:>7} {r['alpha']:>3} {r['h']:>4} {r['c_hat']:>3} "
            f"{r['build_us']:>9.1f} {r['ins_us']:>8.1f} {r['del_us']:>8.1f} {r['flips']:>7} {r['aborts']:>3} "
            f"{r['tri']:>8} {r['k4']:>9}"
        )


if __name__ == "__main__":
    main()
