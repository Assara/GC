"""Exact filtration-preserving reduction of the saved W=5 integer matrix."""
from collections import Counter
from fractions import Fraction
from pathlib import Path

lines = Path(__file__).with_name("w5_full_differential.txt").read_text().splitlines()
columns, rows = map(int, lines[0].split())
row_filtration = list(map(int, lines[1].split()))
assert len(row_filtration) == rows and len(lines) == columns + 2
assert row_filtration == sorted(row_filtration, reverse=True)
pivots, jumps = {}, Counter()
last_filtration = float("inf")
for line in lines[2:]:
    filtration, *entries = map(int, line.split())
    assert len(entries) == rows and filtration <= last_filtration
    last_filtration = filtration
    column = list(map(Fraction, entries))
    assert all(not x or row_filtration[i] >= filtration for i, x in enumerate(column))
    while any(column):
        pivot = max(i for i, x in enumerate(column) if x)
        coefficient = column[pivot]
        if pivot in pivots:
            column = [x - coefficient*y for x, y in zip(column, pivots[pivot])]
        else:
            pivots[pivot] = [x/coefficient for x in column]
            jumps[row_filtration[pivot] - filtration] += 1
            break
    else:
        raise AssertionError("Unexpected kernel of the full differential")

assert jumps == {0: 2, 1: 2, 2: 3}
print("Exact rank over Q:", len(pivots))
print("Pair counts by filtration jump:", dict(sorted(jumps.items())))
for page in range(1, 4):
    cancelled = sum(count for jump, count in jumps.items() if jump < page)
    print(f"E{page}: degree -1 = {columns-cancelled}, degree 0 = {rows-cancelled}")
