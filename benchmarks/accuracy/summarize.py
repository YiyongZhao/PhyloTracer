"""Recompute ordinary HyDe screening frequencies by simulation replicate."""
import csv
from pathlib import Path


def frequencies():
    with Path(__file__).with_name("replicates.tsv").open(encoding="utf-8") as stream:
        data = list(csv.DictReader(stream, delimiter="\t"))
    for design in ("base", "D6", "D3"):
        for origin in ("0", "1"):
            rows = [r for r in data if r["design"] == design and r["origin"] == origin]
            if not rows or len({r["replicate"] for r in rows}) != len(rows):
                raise ValueError(f"Missing or duplicate replicates in {design} / {origin}")
            for field in ("focal", "any_signal", "wrong_h", "matrix_bonferroni"):
                values = {r[field] for r in rows}
                if values == {"NA"}:
                    continue
                if values - {"0", "1"}:
                    raise ValueError(f"Incomplete endpoint {field} in {design} / {origin}")
                yield design, origin, field, sum(int(r[field]) for r in rows), len(rows)
            if origin == "1" and design != "base":
                both = sum(r["focal"] == r["wrong_h"] == "1" for r in rows)
                yield design, origin, "both", both, len(rows)


if __name__ == "__main__":
    for design, origin, endpoint, count, n in frequencies():
        print(f"{design}  origin={origin}  {endpoint:20s} {count}/{n}")
