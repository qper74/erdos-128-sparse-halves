"""Enumerate the 410 triangle-free types on eight vertices."""
import numpy as np

from check_seven_vertex import pairs, relabelings, triangle_free_representatives


def eight_representatives():
    # Every graph has a vertex whose deletion is one of the canonical seven-vertex types.
    seven = triangle_free_representatives()
    edges = pairs(7)
    pending = {g | (mask << len(edges)) for g in seven for mask in range(128)
               if all(not ((g >> b) & (mask >> x) & (mask >> y) & 1)
                      for b, (x, y) in enumerate(edges))}
    reps = []
    while pending:
        g = min(pending)
        reps.append(g)
        pending.difference_update(np.unique(relabelings(8, g)))
    assert len(reps) == 410
    return reps
