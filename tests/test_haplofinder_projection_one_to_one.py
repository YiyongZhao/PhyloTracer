"""One-to-one chromosome projection (names without an N -> kN numeric or suffix structure).

Bug (5_revision/34_haplofinder_conversion_heldout, held-out family H3): the one-to-one path labelled every
supported chromosome pair not chosen by the matching "homeologous", including the partner of a non-homeologous
translocation. Those pairs were scanned, and colour errors inside the translocated segment were reported as
conversion zones. The numeric-offset path labels the same pair "ambiguous" (one donor per target chromosome).

Rule now: matched pairs are primary; a target chromosome not used by the matching is homeologous to the donor with
the highest all-anchor coverage score if that score is >= 1.15 x the runner-up donor's; every other supported pair
is ambiguous (kept in raw colour, not scanned).
"""
from phylotracer import HaploFinder as HF
from phylotracer.HaploFinder import confident_projection_pairs, infer_projection_color_map


# ---------------------------------------------------------------------------
# End-to-end (analysis chain of generate_dotplot, no plotting): translocation partner
# ---------------------------------------------------------------------------

def _translocation_layout(names):
    """Donor chr1/chr2 (100 genes each). Polyploid A1, A2, B1, B2 collinear copies; the last 30 genes of A1
    (A identity) are moved to the end of B2 (non-homeologous translocation). No conversion.
    Three gene-tree colour errors (red -> blue) inside the translocated segment."""
    d1, d2, a1, a2, b1, b2 = names
    g1, g2, pairs = {}, {}, []
    for c, cn in ((1, d1), (2, d2)):
        for i in range(100):
            g1[f"d{c}_{i}"] = [cn, str(1000 + 10000 * i), str(5000 + 10000 * i), "+", str(i + 1)]
    order = {a1: [(f"d1_{i}", "red") for i in range(70)],
             a2: [(f"d2_{i}", "red") for i in range(100)],
             b1: [(f"d1_{i}", "blue") for i in range(100)],
             b2: [(f"d2_{i}", "blue") for i in range(100)] + [(f"d1_{i}", "red") for i in range(70, 100)]}
    flips = {("d1_77", b2), ("d1_85", b2), ("d1_93", b2)}
    for cn, lst in order.items():
        for r, (d, col) in enumerate(lst):
            h = f"{cn}_{r}"
            g2[h] = [cn, str(1000 + 10000 * r), str(5000 + 10000 * r), "+", str(r + 1)]
            if (d, cn) in flips:
                col = "blue"
            pairs.append((d, h, col))
    l1 = [[d1, "100"], [d2, "100"]]
    l2 = [[cn, str(len(lst))] for cn, lst in order.items()]
    return g1, g2, l1, l2, pairs


def _zones(g1, g2, l1, l2, pairs):
    mode, n_sub = HF._detect_mode(l1, l2)
    raw = HF.read_haplofinder_pairs([f"{a}\t{b}\t{c}" for a, b, c in pairs])
    _, pmap = HF.infer_projection_color_map(raw, g1, g2, l1, l2, min_shared_pairs=5)
    blocks = HF.find_gene_conversion(raw, g1, g2, HF.confident_projection_pairs(pmap), min_pairs=10, mode=mode)
    sp = HF.find_gene_pair_info(blocks, raw, g1, g2, "x")
    zr = HF.find_conversion_zones_with_ids_to_file([(a, b, c) for a, b, c, *_ in sp], g1, g2, mode=mode,
                                                   chrs_per_subgenome=n_sub, projection_map=pmap)
    return pmap, {r["zone_id"] for r in zr}


def test_numeric_offset_translocation_partner_is_ambiguous_control():
    g1, g2, l1, l2, pairs = _translocation_layout(("Chr1", "Chr2", "Chr1", "Chr2", "Chr3", "Chr4"))
    pmap, zones = _zones(g1, g2, l1, l2, pairs)
    assert pmap[("Chr1", "Chr1")] == "primary" and pmap[("Chr1", "Chr3")] == "homeologous"
    assert pmap[("Chr1", "Chr4")] == "ambiguous"
    assert zones == set()


def test_one_to_one_translocation_partner_gives_no_zone():
    g1, g2, l1, l2, pairs = _translocation_layout(("chrI", "chrII", "AchrI", "AchrII", "BchrI", "BchrII"))
    pmap, zones = _zones(g1, g2, l1, l2, pairs)
    assert pmap[("chrI", "AchrI")] == "primary" and pmap[("chrI", "BchrI")] == "homeologous"
    assert pmap[("chrII", "AchrII")] == "primary" and pmap[("chrII", "BchrII")] == "homeologous"
    # a non-homeologous translocation partner is not a homeologous pair, and no conversion exists
    assert pmap[("chrI", "BchrII")] == "ambiguous", pmap
    assert zones == set(), f"{len(zones)} conversion zones reported in a genome without conversion"


def test_one_to_one_and_numeric_paths_label_the_same_layout_alike():
    numeric = ("Chr1", "Chr2", "Chr1", "Chr2", "Chr3", "Chr4")
    roman = ("chrI", "chrII", "AchrI", "AchrII", "BchrI", "BchrII")
    pmap_num, _ = _zones(*_translocation_layout(numeric))
    pmap_rom, _ = _zones(*_translocation_layout(roman))
    rename = dict(zip(numeric[:2], roman[:2])), dict(zip(numeric[2:], roman[2:]))
    assert {(rename[0][a], rename[1][b]): p for (a, b), p in pmap_num.items()} == pmap_rom


# ---------------------------------------------------------------------------
# Labelling rule on compact anchor tables
# ---------------------------------------------------------------------------

def _fixture(donors, targets, pair_counts, red_fraction=None, genes=100):
    """pair_counts[(a, b)] unique anchors; red_fraction[(a, b)] share of them coloured red (default 0.5)."""
    g1 = {f"a_{c}_{i}": [c, str(i + 1), str(i + 1), "+", "."] for c in donors for i in range(genes)}
    g2 = {f"b_{c}_{i}": [c, str(i + 1), str(i + 1), "+", "."] for c in targets for i in range(genes)}
    raw = {}
    red_fraction = red_fraction or {}
    for (ca, cb), n in pair_counts.items():
        n_red = round(n * red_fraction.get((ca, cb), 0.5))
        for i in range(n):
            raw[f"a_{ca}_{i}:b_{cb}_{i}"] = "red" if i < n_red else "blue"
    return raw, g1, g2, [[c, str(genes)] for c in donors], [[c, str(genes)] for c in targets]


DONORS = ["alpha", "beta"]
TARGETS = ["Aalpha", "Abeta", "Balpha", "Bbeta"]
PRIMARY_RED = {("alpha", "Aalpha"): 1.0, ("beta", "Abeta"): 1.0,
               ("alpha", "Balpha"): 0.0, ("beta", "Bbeta"): 0.0}


def test_unmatched_target_is_homeologous_to_its_best_supported_donor_only():
    counts = {("alpha", "Aalpha"): 60, ("beta", "Abeta"): 60,
              ("alpha", "Balpha"): 60, ("beta", "Bbeta"): 60,
              ("alpha", "Bbeta"): 15}                       # translocation partner, red (A identity)
    red = {**PRIMARY_RED, ("alpha", "Bbeta"): 1.0}
    interp, proj = infer_projection_color_map(*_fixture(DONORS, TARGETS, counts, red), min_shared_pairs=5)
    assert proj == {("alpha", "Aalpha"): "primary", ("beta", "Abeta"): "primary",
                    ("alpha", "Balpha"): "homeologous", ("beta", "Bbeta"): "homeologous",
                    ("alpha", "Bbeta"): "ambiguous"}
    assert ("alpha", "Bbeta") not in confident_projection_pairs(proj)
    assert interp["a_alpha_0:b_Bbeta_0"] == "red"           # ambiguous: raw colour kept
    assert interp["a_alpha_0:b_Balpha_0"] == "blue"         # homeologous: projection colour


def test_second_donor_on_a_matched_target_is_ambiguous():
    counts = {("alpha", "Aalpha"): 60, ("beta", "Abeta"): 60,
              ("alpha", "Balpha"): 60, ("beta", "Bbeta"): 60,
              ("beta", "Aalpha"): 12}
    _, proj = infer_projection_color_map(*_fixture(DONORS, TARGETS, counts, PRIMARY_RED), min_shared_pairs=5)
    assert proj[("alpha", "Aalpha")] == "primary"
    assert proj[("beta", "Aalpha")] == "ambiguous"


def test_unmatched_target_without_a_clear_best_donor_is_ambiguous():
    # Bbeta is a fusion of equal parts of alpha and beta: no donor reaches 1.15 x the other
    counts = {("alpha", "Aalpha"): 60, ("beta", "Abeta"): 60,
              ("alpha", "Balpha"): 60, ("alpha", "Bbeta"): 30, ("beta", "Bbeta"): 32}
    red = {("alpha", "Aalpha"): 1.0, ("beta", "Abeta"): 1.0}
    red.update({k: 0.0 for k in counts if k[1].startswith("B")})
    _, proj = infer_projection_color_map(*_fixture(DONORS, TARGETS, counts, red), min_shared_pairs=5)
    assert proj[("alpha", "Balpha")] == "homeologous"
    assert proj[("alpha", "Bbeta")] == "ambiguous" and proj[("beta", "Bbeta")] == "ambiguous"


def test_homeolog_choice_uses_all_anchors_not_red_anchors():
    # The true homeolog has only blue (duplication) anchors; the translocation partner has fewer, all red.
    counts = {("alpha", "Aalpha"): 60, ("beta", "Abeta"): 60,
              ("beta", "Balpha"): 20, ("alpha", "Balpha"): 70,
              ("beta", "Bbeta"): 70}
    red = {**PRIMARY_RED, ("beta", "Balpha"): 1.0, ("beta", "Bbeta"): 0.0}
    _, proj = infer_projection_color_map(*_fixture(DONORS, TARGETS, counts, red), min_shared_pairs=5)
    assert proj[("alpha", "Balpha")] == "homeologous"
    assert proj[("beta", "Balpha")] == "ambiguous"


def test_hexaploid_without_digits_gets_one_homeolog_per_extra_target():
    targets = ["Aalpha", "Abeta", "Balpha", "Bbeta", "Dalpha", "Dbeta"]
    counts = {("alpha", "Aalpha"): 60, ("beta", "Abeta"): 60,
              ("alpha", "Balpha"): 55, ("beta", "Bbeta"): 55,
              ("alpha", "Dalpha"): 50, ("beta", "Dbeta"): 50}
    red = {k: (1.0 if k[1].startswith("A") else 0.0) for k in counts}
    _, proj = infer_projection_color_map(*_fixture(DONORS, targets, counts, red), min_shared_pairs=5)
    assert proj == {("alpha", "Aalpha"): "primary", ("beta", "Abeta"): "primary",
                    ("alpha", "Balpha"): "homeologous", ("beta", "Bbeta"): "homeologous",
                    ("alpha", "Dalpha"): "homeologous", ("beta", "Dbeta"): "homeologous"}


def test_unconfident_matching_still_labels_everything_ambiguous():
    counts = {("alpha", "Aalpha"): 20, ("alpha", "Abeta"): 20,
              ("beta", "Aalpha"): 20, ("beta", "Abeta"): 20}
    red = {k: 1.0 for k in counts}
    _, proj = infer_projection_color_map(*_fixture(DONORS, ["Aalpha", "Abeta"], counts, red), min_shared_pairs=5)
    assert set(proj.values()) == {"ambiguous"}


# ---------------------------------------------------------------------------
# Disjoint chromosome suffixes (5_revision/56): 1S/2S vs 1A/1B/2A/2B
# ---------------------------------------------------------------------------

def test_disjoint_suffixes_fall_back_to_density_matching():
    """Donor suffix S shares no letter with target suffixes A/B (subgenome labels of the polyploid):
    the suffixes say nothing about which target is primary. Before the fix the suffix path found no
    same-suffix pair and called every pair ambiguous; now the one-to-one density path is used, the same
    as for names without suffixes."""
    suffixed = ("1S", "2S", "1A", "2A", "1B", "2B")
    roman = ("chrI", "chrII", "AchrI", "AchrII", "BchrI", "BchrII")
    pmap_suf, _ = _zones(*_translocation_layout(suffixed))
    pmap_rom, _ = _zones(*_translocation_layout(roman))
    assert pmap_suf[("1S", "1A")] == "primary" and pmap_suf[("1S", "1B")] == "homeologous", pmap_suf
    rename = dict(zip(suffixed, roman))
    assert {(rename[a], rename[b]): v for (a, b), v in pmap_suf.items()} == pmap_rom


def test_shared_suffix_still_uses_suffix_path():
    """Control: a donor suffix shared with the targets (1A/2A vs 1A/1B/2A/2B) keeps the suffix path."""
    pmap, _ = _zones(*_translocation_layout(("1A", "2A", "1A", "2A", "1B", "2B")))
    assert pmap[("1A", "1A")] == "primary" and pmap[("1A", "1B")] == "homeologous", pmap
