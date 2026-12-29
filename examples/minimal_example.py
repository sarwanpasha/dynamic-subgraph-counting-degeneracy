"""Minimum working example for AdaptiveDegeneracyCounter."""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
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
