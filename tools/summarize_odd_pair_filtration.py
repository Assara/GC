#!/usr/bin/env python3
"""Collect completed first-page dimensions; missing computations stay missing."""
import csv
from pathlib import Path
import sys

root, destination = map(Path, sys.argv[1:])
destination.mkdir(parents=True, exist_ok=True)
rows = []
complete = {}
maximum = max([10] + [int(p.name.split("_")[0][1:]) for p in root.glob("L*_*") if p.is_dir()])
for loop in range(3, maximum + 1):
    for parity in ("even", "odd"):
        path = root / f"L{loop}_{parity}" / "homology.tsv"
        if not path.exists():
            continue
        stage = list(csv.DictReader(path.open(), delimiter="\t"))
        rows.extend(stage)
        if len(stage) == loop * (2 * loop - 5):
            complete[loop, parity] = stage

if not rows:
    sys.exit("No completed homology rows yet")
for filename, selected in (("dimensions.tsv", rows),
                           ("nonzero.tsv", [r for r in rows if int(r["e1_dimension"])])):
    with (destination / filename).open("w") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys(), delimiter="\t")
        writer.writeheader()
        writer.writerows(selected)

violations = [r for r in rows if int(r["e1_dimension"]) and not int(r["all_3_4_valent"])]
lines = ["# Odd-valence-pair filtration: first-page dimensions", "",
         "Field: F32783. Both graph-complex parity conventions. Simple, cut-vertex-free,",
         "at least trivalent graphs; parallel-edge contraction targets are discarded.", "",
         "Here p is half the number of odd-valent vertices; E1 is homology of the",
         "p-preserving contraction differential. The conjectured support is V=L-1+p,",
         "which is exactly the locus of 3–4-valent graphs.", "",
         f"Completed loop/parity cases: {len(complete)}/{2*(maximum-2)}. Off-locus nonzero entries: {len(violations)}.", "",
         "Tables give total E1 dimension at each p, summed over V. A dash means",
         "p is outside the possible range. Only fully computed cases appear.", ""]
for parity in ("even", "odd"):
    lines += [f"## {parity.capitalize()} parity", "",
              "| L | " + " | ".join(f"p={p}" for p in range(maximum)) + " | Ranks |",
              "|---|" + "---:|" * maximum + "---|"]
    for loop in range(3, maximum + 1):
        stage = complete.get((loop, parity))
        if stage is None:
            continue
        values = [str(sum(int(r["e1_dimension"]) for r in stage if int(r["odd_pairs"]) == p))
                  if p < loop else "—" for p in range(maximum)]
        exact = all(int(r["ranks_exact"]) for r in stage)
        lines.append(f"| {loop} | " + " | ".join(values) + f" | {'exact' if exact else 'some probabilistic'} |")
    lines.append("")
lines += ["## Interpretation", ""]
if violations:
    lines += ["The computed table has off-locus entries:", "",
              "| L | Parity | V | p | E1 dimension | Exact ranks |", "|---|---|---|---|---|---|"]
    for r in violations:
        lines.append("| " + " | ".join(r[k] for k in ("loop", "parity", "vertices", "odd_pairs", "e1_dimension", "ranks_exact")) + " |")
else:
    lines += ["Every computed nonzero entry lies at V=L-1+p. The computed range supports",
              "the conjecture over this field and in this graph model; it is not a",
              "proof for all loops, characteristic zero, or a larger filtered complex."]
lines += ["", "`dimensions.tsv` includes individual bidegrees, both differential ranks,",
          "zeros, and exactness flags. `nonzero.tsv` contains only nonzero entries.", "",
          "Method: exact degree-one pivot removal followed by Block Wiedemann on",
          "the remaining core (width 16, seed 17, one trial, eight threads). Small",
          "cores are checked by exact elimination. All adjacent d0 products are",
          "checked over the integers. No homology vectors were reconstructed.", "",
          f"Run data and live logs: `{root}`.", "",
          "See `GraphHomology/OddPairFiltration.md` for definitions and reproduction.", ""]
(destination / "README.md").write_text("\n".join(lines))
print(f"Completed {len(complete)}/{2*(maximum-2)} cases; {len(violations)} off-locus entries; report: {destination}")
