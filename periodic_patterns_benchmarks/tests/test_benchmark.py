"""Test against the actual individual report exporter, not hand-written schemas."""
import json
from pathlib import Path
import shutil
import numpy as np
import pandas as pd
import pytest
from scipy.sparse import coo_matrix
from periodic_patterns import Config
from periodic_patterns.main import run_experiment, example_matrix
from periodic_patterns.benchmark import collect, aggregate, build, coverage_band, compare_methods


def export(root, name='bcsstk_test', A=None, b=2, rule=2, **kwargs):
    return run_experiment(example_matrix() if A is None else A,Config(b=b,c_rule=rule),name=name,progress=False,**kwargs).save(root)


def test_aggregation_real_exports(tmp_path):
    export(tmp_path, name='bcsstk_test')
    export(tmp_path, name='can_test', A=np.ones((4,4)),b=1)
    groups,audit=collect([tmp_path]); assert len(groups)==1 and audit.empty
    _,m,e,c=next(iter(groups.values())); t=aggregate(m,e,c)
    assert len(m)==4
    assert t['benchmark_information'].iloc[0].to_dict()=={'distinct_matrices':2,'matrix_block_pairs':2}
    assert len(t['algorithm_comparison'])==2
    for method,g in m.groupby('method'):
        d=t['direction_summary'].query('method == @method and direction == "diagonal"').iloc[0]
        assert d.mean_coverage==pytest.approx((1+10/16)/2)
        assert d.weighted_coverage==pytest.approx(19/25)
        assert t['complementarity_categories'].query('method == @method').mean_fraction.sum()==pytest.approx(1)
    for key,g in t['all_events'].groupby(['matrix','block_size','method']):
        x=m[(m.matrix==key[0])&(m.block_size==key[1])&(m.method==key[2])].iloc[0]
        assert g.overall_contribution.sum()==pytest.approx(x.overall_coverage)
        assert g.cumulative_contribution.iloc[-1]==pytest.approx(x.overall_coverage)
        assert (g.overall_contribution-g.frequency*g.overall_coverage).abs().max()<1e-10
    assert not any('median' in col or 'std' in col or 'weighted_saving' in col for f in t.values() for col in f.columns)


def test_config_dedup_and_incomplete(tmp_path):
    first=export(tmp_path/'local')
    copied=tmp_path/'colab'/first.parent.parent.name/first.parent.name/first.name
    shutil.copytree(first,copied)
    export(tmp_path/'local',rule=3)
    partial=export(tmp_path/'local',name='incomplete')
    (partial/'holes'/'event_intervals.json').unlink()
    export(tmp_path/'local',name='restricted',directions=('row',))
    (tmp_path/'local'/'run_missing').mkdir()
    groups,audit=collect([tmp_path/'local',tmp_path/'colab'])
    assert len(groups)==2
    assert sum(len(v[1]) for v in groups.values())==5
    assert (audit.status=='duplicate').sum()==2
    assert (audit.status=='excluded').sum()==3
    assert any('Missing event_intervals' in reason for reason in audit.reason)


def test_best_sizes_and_thresholds(tmp_path):
    for b in (1,2): export(tmp_path,name='can_test',A=np.ones((8,8)),b=b)
    _,m,e,c=next(iter(collect([tmp_path])[0].values())); t=aggregate(m,e,c)
    assert len(t['matrix_summary'])==2
    assert set(t['matrix_summary'].tied_best_block_sizes)=={'1|2'}
    assert len(t['all_experiments'])==4
    assert [coverage_band(v) for v in (0,.299,.3,.599,.6,.899,.9,1)]==['[0,30%)']*2+['[30,60%)']*2+['[60,90%)']*2+['[90,100%]']*2


def test_legacy_period_and_complementarity(tmp_path):
    run=export(tmp_path)
    for method in ('exact','holes'):
        folder=run/method
        c=pd.read_csv(folder/'complementarity.csv'); c.category=c.category.str.replace('_only','',regex=False); c.to_csv(folder/'complementarity.csv',index=False)
        p=pd.read_csv(folder/'periods.csv'); p[['p','alpha','event_coverage']].to_csv(folder/'period_events.csv',index=False)
        p.drop(columns=['alpha','event_coverage']).drop_duplicates('p').to_csv(folder/'periods.csv',index=False)
    _,m,e,c=next(iter(collect([tmp_path])[0].values()))
    assert len(m)==2 and 'row_only' in set(c.category)


def test_empty_and_one_method(tmp_path):
    export(tmp_path,name='empty',A=coo_matrix((4,4)),methods=('exact',))
    _,m,e,c=next(iter(collect([tmp_path])[0].values())); t=aggregate(m,e,c)
    assert t['all_experiments'].iloc[0].coverage_class=='undefined'
    assert t['algorithm_comparison'].empty
    assert t['all_events'].empty
    assert pd.isna(t['direction_summary'].iloc[0].mean_coverage)
    manifest=build([tmp_path],tmp_path/'out')
    p=tmp_path/'out'/manifest['snapshot']/manifest['configurations'][0]['id']
    # Simulate dashboard reloading serialized CSVs.
    t2=aggregate(*(pd.read_csv(p/f'{name}.csv') for name in ('all_experiments','all_events','all_complementarity')))
    assert t2['all_events'].empty


def test_separate_matching_runs_and_conflicting_partition(tmp_path):
    export(tmp_path,name='same',methods=('exact',))
    export(tmp_path,name='same',methods=('holes',))
    export(tmp_path,name='different',methods=('exact',))
    export(tmp_path,name='different',A=np.ones((4,4)),methods=('holes',))
    _,m,e,c=next(iter(collect([tmp_path])[0].values()))
    assert compare_methods(m).matrix.tolist()==['same']


def test_snapshot_never_overwrites_previous(tmp_path):
    export(tmp_path/'source')
    a=build([tmp_path/'source'],tmp_path/'output')
    b=build([tmp_path/'source'],tmp_path/'output')
    assert a['snapshot']!=b['snapshot']
    assert (tmp_path/'output'/a['snapshot']).is_dir()
    assert json.loads((tmp_path/'output'/'manifest.json').read_text())['snapshot']==b['snapshot']


def test_cross_platform_json_fingerprint(tmp_path):
    export(tmp_path/'local',name='same',methods=('exact',))
    run=export(tmp_path/'colab',name='same',methods=('holes',))
    file=run/'event_details.json'
    data=json.loads(file.read_text())
    file.write_bytes(json.dumps(data,indent=2).replace('\n','\r\n').encode()+b'\r\n')
    _,m,e,c=next(iter(collect([tmp_path])[0].values()))
    assert len(compare_methods(m))==1
