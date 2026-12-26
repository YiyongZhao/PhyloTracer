"""Keep GD utility checks and audit the new family-level denominators."""
import math
import json
import pytest
from phylotracer import gd_diagnostics as diag
from test_hybrid_workflow import fixture_files, read, run

def test_all_support_reasons():
    # Actual permissive production defaults remain unchanged.
    assert diag.DEFAULTS == dict(
        gd_support=50,
        clade_support=0,
        dup_species_num=1,
        dup_species_percent=0,
        max_topology_distance=math.inf,
    )
    assert diag.failures([math.nan, 60, 80], 1, 4, 4, diag.DEFAULTS) == "gd_support"
    assert not diag.failures([50, 60, 80], 1, 4, 4, diag.DEFAULTS)

    # Explicit strict settings exercise all 5 failure reasons.
    settings = dict(
        diag.DEFAULTS,
        clade_support=.7,
        dup_species_num=2,
        dup_species_percent=.5,
        max_topology_distance=1,
    )
    assert diag.failures([math.nan, 60, 80], 1, 4, 4, settings) == (
        "gd_support,clade_support,shared_species,overlap_fraction,deepvar")
    assert not diag.failures([50, 70, 70], 2, 4, 1, settings)


@pytest.mark.parametrize('n', [1,5,20])
def test_cli_join_and_parallel(tmp_path,n):
    fixture_files(tmp_path,n)
    for folder,count in [('serial','1'),('parallel','3')]:
        assert run(tmp_path,folder,'--threads',count)==0
    base=tmp_path/'serial'
    for name in (
        'per_unit_topologies.tsv',
        'diagnostics/parent_pairs.tsv',
        'diagnostics/unit_selection.tsv',
        'diagnostics/stage2_family_assignments.tsv',
    ):
        assert (base/name).read_bytes()==(tmp_path/'parallel'/name).read_bytes()
    votes={(r['og_id'],r['unit_id']) for r in read(base/'per_unit_topologies.tsv') if r['family_vote']=='True'}
    assert len(votes)==n and not (base/'duplication_ids.jsonl').exists()
    for r in read(base/'diagnostics/stage2_family_assignments.tsv'):
        assert (r['og_id'],r['unit_id']) in votes
    assert json.loads((base/'hybrid_decision.json').read_text())['usable_families']==n


@pytest.mark.parametrize('masked', ['b','d'])
def test_both_copies_must_be_callable(tmp_path,masked):
    fixture_files(tmp_path,3)
    for i in range(3):
        path=tmp_path/f'f{i}.fa'
        lines=path.read_text().splitlines()
        lines[lines.index('>'+masked+str(i))+1]='N'*240
        path.write_text('\n'.join(lines)+'\n')
    assert run(tmp_path,'out')==0
    assert read(tmp_path/'out/hybrid_results.tsv')[0]['hyde_status']=='NO_USABLE_ALIGNMENTS'
    assert all(r['included_in_stage2']=='False' for r in read(tmp_path/'out/diagnostics/alignment_qc.tsv'))
