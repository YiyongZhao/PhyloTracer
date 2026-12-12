"""Minor review fix 2 (GD_Loss_Tracker): a --target_species name that is not in --input_imap gave
empty tables and exit code 0; it is now an input error that names the species and the closest valid
names."""

from _release_helpers import TREE_GD, cli, no_traceback, write_inputs


def _run(tmp_path, *extra):
    write_inputs(tmp_path, {"F1": TREE_GD})
    return cli(tmp_path, "GD_Loss_Tracker", "--input_GF_list", "gf.txt", "--input_sps_tree", "sp.nwk",
               "--input_imap", "imap", "--output_dir", "out", *extra)


def test_unknown_target_species_is_an_input_error(tmp_path):
    p = _run(tmp_path, "--target_species", "A", "--target_species", "Bb")
    assert p.returncode == 2 and no_traceback(p)
    assert "--target_species: species not in --input_imap: 'Bb' (closest: B)" in p.stderr
    assert "Species in --input_imap (5): A, B, C, D, E" in p.stderr
    assert not (tmp_path / "out" / "gd_loss.csv").exists()


def test_known_target_species_still_filter(tmp_path):
    p = _run(tmp_path, "--target_species", "A")
    assert p.returncode == 0, p.stderr[-1500:]
    rows = (tmp_path / "out" / "gd_loss.csv").read_text().splitlines()
    assert len(rows) > 1


def test_gd_node_with_one_species_twice_is_an_input_error(tmp_path):
    """ete3 returns the root as the MRCA of one species twice, so 'A,A' kept the root GD events only."""
    p = _run(tmp_path, "--gd_node", "A,A")
    assert p.returncode == 2 and no_traceback(p)
    assert "--gd_node: 'A,A' names one species twice" in p.stderr
