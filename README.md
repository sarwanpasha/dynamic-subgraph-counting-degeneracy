# Dynamic Subgraph Counting Parameterized by Degeneracy

Reference implementation, brute-force verification suite, and reproducible SNAP benchmarks for the manuscript:

> **Dynamic Subgraph Counting Parameterized by Degeneracy**
> Sarwan Ali, Department of Neurology, Columbia University, New York, NY

## Summary

This repository implements dynamic graph data structures that maintain exact (non-induced) counts of six connected small subgraphs—the **triangle ($K_3$)**, **$2$-path ($P_3$)**, **claw ($K_{1,3}$)**, **$4$-path ($P_4$)**, **paw**, and **$4$-clique ($K_4$)**—together with on-demand **per-vertex triangle counts $t_v$**, parameterized by the graph **degeneracy $\alpha$** rather than the coarser $h$-index.

Both theoretical variants from the paper are provided:

| Variant | Model | Insert (expected amortized) | Delete (expected amortized) | Space | Query |
|---|---|---|---|---|---|
| `DegeneracyCounter` | Promise on $\alpha$ (Theorem 1) | $O(\alpha^2 + \frac{\log n}{\alpha})$ | $O(\alpha^2 \log n + \frac{\log^2 n}{\alpha})$ | $O(m\alpha^2)$ | $O(1)$ global; $O(\alpha^2)$ for $t_v$ |
| `AdaptiveDegeneracyCounter` | No promise on $\alpha$ (Theorem 2) | $O(\alpha_{\max}^2 \log n + \log^2 n)$ | $O(\alpha_{\max}^2)$ | $O(m\hat{c}^2)$ | $O(1)$ global; $O(\hat{c}^2)$ for $t_v$ |

Restricted to the three-vertex induced census, the claw, and the $4$-path, the $\alpha^2$ factors drop to $\alpha$ (and space drops to $O(m\alpha)$). In the adaptive variant, scheduled Matula–Beck $O(m)$ epoch rebuilds every $\lfloor m_0 / 2 \rfloor$ deletions also adapt $\hat{c}$ downward when the graph becomes sparse.

## Repository Layout

```
.
├── Makefile
├── LICENSE
├── README.md
├── src/
│   ├── __init__.py
│   └── degeneracy_counter.py    # DegeneracyCounter, AdaptiveDegeneracyCounter, Matula-Beck peeling
├── tests/
│   └── test_verify.py           # Brute-force verifier for all 6 counts, 5 tables, t_v, and cascades
├── examples/
│   └── minimal_example.py       # Self-contained minimal working example
└── experiments/
    └── bench_snap.py            # Reproducible SNAP benchmark (downloads datasets on demand)
```

## Requirements & Setup

- Python 3.8 or later (standard library only; no third-party packages required).

```bash
git clone https://github.com/sarwanpasha/dynamic-subgraph-counting-degeneracy.git
cd dynamic-subgraph-counting-degeneracy
make test
```

## Minimum Working Example

Run `make example` or `python3 examples/minimal_example.py`:

```python
from src.degeneracy_counter import AdaptiveDegeneracyCounter

ds = AdaptiveDegeneracyCounter(n=5)

# Build K_4 on {0, 1, 2, 3} plus pendant edge (3, 4)
for u, v in [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3), (3, 4)]:
    ds.insert_edge(u, v)

print("After insertions:", ds.counts())
print("Per-vertex triangles t_v:", [ds.query_tv(v) for v in range(5)])

# Delete edge (0, 1)
ds.delete_edge(0, 1)
print("After deleting (0, 1):", ds.counts())
print("Per-vertex triangles t_v:", [ds.query_tv(v) for v in range(5)])
```

Verified output:

```text
After insertions: {'tri': 4, 'p2': 15, 'claw': 7, 'p4': 18, 'paw': 15, 'k4': 1}
Per-vertex triangles t_v: [3, 3, 3, 3, 0]
After deleting (0, 1): {'tri': 2, 'p2': 11, 'claw': 5, 'p4': 10, 'paw': 6, 'k4': 0}
Per-vertex triangles t_v: [1, 1, 2, 2, 0]
```

## Running the Brute-Force Verifier

The verifier checks every global count (`tri`, `p2`, `claw`, `p4`, `paw`, `k4`), every sparse table (`D`, `Dw`, `G`, `D3`, `T`), every per-vertex triangle count `t_v`, and the mid-cascade out-degree invariant against independent brute-force recomputation:

```bash
make test     # runs unittest discovery
make verify   # prints detailed operation, flip, and rebuild counts
```

## Reproducing the SNAP Experiments

`experiments/bench_snap.py` downloads five real-world graphs directly from the [Stanford Network Analysis Project (SNAP)](https://snap.stanford.edu/data/) into `experiments/data/` (`p2p-Gnutella08`, `as20000102`, `oregon1_010331`, `ca-GrQc`, and `ca-HepTh`), builds `AdaptiveDegeneracyCounter` from an empty graph in random edge order, and benchmarks steady-state edge deletions and re-insertions:

```bash
make bench
```

To download the datasets manually:

```bash
mkdir -p experiments/data
for g in p2p-Gnutella08 as20000102 oregon1_010331 ca-GrQc ca-HepTh; do
  curl -LO --output-dir experiments/data "https://snap.stanford.edu/data/${g}.txt.gz"
done
```

## Citation

```bibtex
@misc{ali2026dynamic,
  author       = {Sarwan Ali},
  title        = {Dynamic Subgraph Counting Parameterized by Degeneracy},
  year         = {2026},
  howpublished = {Manuscript},
  note         = {S. Ali et al., manuscript}
}
```

## License

This project is released under the [MIT License](LICENSE).
