"""Hand-calculated chromosome intervals and gene-pair counts."""

import pytest

from phylotracer.HaploFinder import find_conversion_zones_with_ids_to_file


def _zones(pattern, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    data, gff_a, gff_b = [], {}, {}
    for i, c in enumerate(pattern):
        a, b = f"a{i}", f"b{i}"
        data.append((a, b, {"R": "red", "B": "blue"}[c]))
        gff_a[a] = ["Chr1", str(i + 1), str(i + 1), "+", "."]
        gff_b[b] = ["Chr1", str(i + 1), str(i + 1), "+", "."]
    records = find_conversion_zones_with_ids_to_file(data, gff_a, gff_b, mode="intra", chrs_per_subgenome=10,
                                                    min_run=3, terminal_zones=False)
    zones = {}
    for r in records:
        zones.setdefault(r["zone_id"], []).append(int(r["gene1"][1:]))
    return [sorted(v) for _, v in sorted(zones.items())]


@pytest.mark.parametrize("pattern, expected", [
    ("RBBBR", [[0, 1, 2, 3, 4]]),
    ("RRBBBRR", [[1, 2, 3, 4, 5]]),
    ("RBBBBBR", [[0, 1, 2, 3, 4, 5, 6]]),
    ("RBBR", []),                    # island shorter than 3
    ("BBBRR", []),                   # no leading red flank
    ("RBBB", []),                    # no trailing red flank
    ("RBBBRBBBR", [[0, 1, 2, 3, 4], [4, 5, 6, 7, 8]]),   # shared flank counts for both
    ("RRBBBRRBBBRR", [[1, 2, 3, 4, 5], [6, 7, 8, 9, 10]]),
])
def test_zone_patterns(pattern, expected, tmp_path, monkeypatch):
    assert _zones(pattern, tmp_path, monkeypatch) == expected
