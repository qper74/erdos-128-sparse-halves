"""Independently check the extremal edge lists in census output."""
import sys
from itertools import combinations


def verify(lines):
    bounds = {}
    checked = set()
    for line in lines:
        fields = line.split()
        if not fields:
            continue
        if fields[0] == "witness":
            order = int(fields[1])
            rounding = fields[2]
            key = (order, rounding)
            if key in checked:
                raise ValueError(f"Duplicate extremizer for {key}")
            edges = {tuple(map(int, edge.split("-"))) for edge in fields[3:]}
            if len(edges) != len(fields[3:]) or any(
                not 0 <= u < v < order for u, v in edges
            ):
                raise ValueError(f"Invalid edge list for {key}")
            for triple in combinations(range(order), 3):
                if all(pair in edges for pair in combinations(triple, 2)):
                    raise ValueError(f"Triangle {triple} in extremizer for {key}")
            size = (order + (rounding == "ceil")) // 2
            minimum = min(
                sum(pair in edges for pair in combinations(half, 2))
                for half in combinations(range(order), size)
            )
            if minimum != bounds[key]:
                raise ValueError(f"Expected {bounds[key]} for {key}, found {minimum}")
            checked.add(key)
        elif fields[0].isdigit():
            order, count, floor, ceil = map(int, fields)
            if (order, "floor") in bounds or count <= 0 or 50 * floor > order**2:
                raise ValueError(f"Invalid summary row for order {order}")
            bounds[order, "floor"] = floor
            if order % 2:
                bounds[order, "ceil"] = ceil
            elif floor != ceil:
                raise ValueError(f"Different floor and ceil bounds for even order {order}")
        elif line.rstrip() != "order maximal_triangle_free floor_max ceil_max":
            raise ValueError(f"Unrecognized summary or witness row: {line!r}")

    if not bounds or checked != bounds.keys():
        raise ValueError("Missing extremizer")
    print(f"Verified {len(checked)} extremizers against every relevant half")


if __name__ == "__main__":
    verify(sys.stdin)
