"""The exported FASTAs must reproduce the primary matrices, including copy-specific masks."""
import hashlib
from itertools import groupby

from Bio import SeqIO

from phylotracer import hybrid_prescreen as hp
from test_hybrid_workflow import fixture_files, read, run


def test_ten_actual_primary_alignments(tmp_path, monkeypatch):
    fixture_files(tmp_path, 100)
    # Distinguish families and copies even when the same number of sites survives.
    for i in range(100):
        path = tmp_path / f"f{i}.fa"
        records = list(SeqIO.parse(path, "fasta"))
        for record in records:
            record.seq = record.seq[:i] + ("C" if record.id.startswith("b") else "G") + record.seq[i+1:]
        SeqIO.write(records, path, "fasta")

    tested = []
    original = hp._run_phyde_arrays

    def capture(*args, **kwargs):
        tested.append([seq.tobytes() for seq in args[:4]])
        return original(*args, **kwargs)

    monkeypatch.setattr(hp, "_run_phyde_arrays", capture)
    assert run(tmp_path, "out", "--split_groups", "10") == 0
    out = tmp_path / "out"
    directory = out / "alignments"
    assert sorted(p.name for p in directory.glob("*.fasta")) == [
        f"group_{b:03d}.fasta" for b in range(1, 11)
    ]
    rows = read(directory / "alignment_manifest.tsv")
    assigned = read(out / "diagnostics/stage2_family_assignments.tsv")
    expected = [(r["batch"], r["og_id"], r["unit_id"]) for r in assigned if r["arm"] == "eligible_2copy"]
    assert [(r["batch"], r["og_id"], r["unit_id"]) for r in rows] == sorted(expected, key=lambda x: int(x[0]))
    assert len(rows) == 100
    for batch, members in groupby(rows, key=lambda r: int(r["batch"])):
        group = list(members)
        path = directory / f"group_{batch:03d}.fasta"
        records = list(SeqIO.parse(path, "fasta"))
        assert [r.id for r in records] == ["O", "A", "B", "C"]
        # First invocation is pooled, followed by the ten primary batches.
        assert [bytes(r.seq) for r in records] == tested[batch]
        assert len(group) == 10
        for index, row in enumerate(group):
            assert row["file"] == path.name
            assert row["sha256"] == hashlib.sha256(path.read_bytes()).hexdigest()
            assert int(row["sites"]) == len(records[0].seq) == 4800
            assert int(row["order"]) == index + 1
            assert (int(row["start"]), int(row["end"])) == (480 * index + 1, 480 * (index + 1))


def test_single_group_preserves_masked_copies_even_when_untestable(tmp_path):
    fixture_files(tmp_path, 2)
    (tmp_path / "seqs").write_text("f0\tf0.fa\n")
    (tmp_path / "f0.fa").write_text(">o0\nACGT\n>a0\nGGCC\n>b0\nT-NC\n>d0\nNACT\n>c0\nTTAA\n")
    assert run(tmp_path, "out") == 0
    directory = tmp_path / "out/alignments"
    assert [p.name for p in directory.glob("*.fasta")] == ["group_001.fasta"]
    assert (directory / "group_001.fasta").read_text() == ">O\nATCGT\n>A\nGCGCC\n>B\nTCACT\n>C\nTATAA\n"
    row, = read(directory / "alignment_manifest.tsv")
    assert (row["og_id"], row["copy1_cols"], row["copy2_cols"], row["sites"]) == ("f0", "2", "3", "5")


def test_empty_batches_and_no_usable_sites(tmp_path):
    fixture_files(tmp_path, 3)
    blocks = tmp_path / "blocks"
    blocks.write_text("a0\tlinked\na1\tlinked\na2\tlinked\n")
    assert run(tmp_path, "linked", "--split_groups", "10", "--gene_blocks", str(blocks)) == 0
    assert [p.name for p in (tmp_path / "linked/alignments").glob("*.fasta")] == ["group_001.fasta"]
    for path in tmp_path.glob("*.fa"):
        path.write_text(">absent\nNNN\n")
    assert run(tmp_path, "missing", "--split_groups", "10") == 0
    assert not (tmp_path / "missing/alignments").exists()
    assert run(tmp_path, "skipped", "--min_pair", "50") == 0
    assert not (tmp_path / "skipped/alignments").exists()


def test_alignment_bytes_are_reproducible(tmp_path):
    fixture_files(tmp_path, 11)
    assert run(tmp_path, "one", "--split_groups", "3") == 0
    trees = tmp_path / "trees"
    trees.write_text("".join(reversed(trees.read_text().splitlines(keepends=True))))
    assert run(tmp_path, "two", "--split_groups", "3", "--threads", "2", "--keep_diagnostics") == 0
    first = tmp_path / "one/alignments"
    second = tmp_path / "two/alignments"
    assert {p.name: p.read_bytes() for p in first.iterdir()} == {p.name: p.read_bytes() for p in second.iterdir()}
