"""Tests for surviving mutants of watchdog round 3 (5_revision/63_watchdog_r3, mutation/).

WD3-M1 (M018): GD_Loss_Visualizer.warn_species_not_in_tree guards ``species_i < len(cols)``; a row
that ends just before the Species column must not stop the run with a traceback.
"""

import os
import shutil

from _wd1_helpers import EXAMPLES, run_cli

PARSIMONY = os.path.join(EXAMPLES, "12_GD_Loss_Tracker", "gd_loss_tracker", "parsimony")


def test_gd_loss_row_ending_before_the_species_column_does_not_crash(tmp_path):
    shutil.copy(os.path.join(PARSIMONY, "numed_sptree.nwk"), tmp_path)
    with open(os.path.join(PARSIMONY, "gd_loss.csv"), encoding="utf-8") as handle:
        text = handle.read()
    header = text.splitlines()[0].split(",")
    species_i = header.index("Species")
    short_row = ",".join(["OG_short", "1", "S1", "NA", "NA", "97.0", "N7", "NA", "NA"][:species_i])
    with open(tmp_path / "gd_loss.csv", "w", encoding="utf-8") as out:
        out.write(text.rstrip("\n") + "\n" + short_row + "\n")
    proc = run_cli(tmp_path, ["GD_Loss_Visualizer", "--gd_loss_result", "gd_loss.csv",
                              "--input_sps_tree", "numed_sptree.nwk", "--output_dir", "out"])
    assert "Traceback (most recent call last)" not in proc.stderr, proc.stderr[-1500:]
    assert proc.returncode == 0, proc.stderr[-1500:]
