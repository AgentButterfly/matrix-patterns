import random
from math import isclose
import numpy as np
import pytest
from scipy.sparse import coo_matrix
from periodic_patterns import *
from periodic_patterns.main import example_matrix, prepare, run_exact, run_holes, load_matrix


def distribution(times):
    return Distribution(1,'row',1,tuple(times),(1,max(times,default=1)))


def test_G_and_D():
    A = coo_matrix(([2,3,4,5,6,7,1,-1], ([0,1,2,3,4,4,0,0],[2,3,4,5,0,1,0,0])),shape=(5,6))
    analysis = construct_G(A,2)
    assert analysis.grid_shape == (3,3)
    assert len(analysis.blocks) == 3
    alpha = analysis.blocks[1,2].type
    assert analysis.events[alpha].G == {(1,2),(2,3)}
    assert analysis.blocks[3,1].shape == (1,2)
    D = construct_D(analysis)
    assert D[alpha,'diagonal',1].positions == (1,2)
    assert D[alpha,'diagonal',1].block_position(2) == (2,3)
    assert D[analysis.blocks[3,1].type,'diagonal',-2].bounds == (3,3)


def test_empty_and_boundary():
    a = construct_G(coo_matrix((0,5)),2)
    assert a.grid_shape == (0,3) and not a.events and not construct_D(a)
    d = distribution([])
    c = Config()
    assert candidate_periods(d,c,'holes') == ()
    assert greedy_exact(d,[],c).representation_cost == 0
    assert greedy_holes(d,{},c).coverage == 0


def test_periods_and_maximal_runs():
    d = distribution([1,7,13,25])
    c = Config()
    assert candidate_periods(d,c,'exact') == (6,12)
    assert candidate_periods(d,c,'holes') == tuple(range(1,13))
    d = distribution([2,4,5,8,11,13,14,16,19,22])
    cls = construct_residue_classes(d,[3])
    intervals = construct_exact_intervals(cls,3)
    assert [I.occurrences for I in intervals] == [(13,16,19,22),(2,5,8,11,14)]
    for I in intervals:
        assert I.tau-I.p not in d.D and I.last+I.p not in d.D
        assert not I.holes


def test_static_exact_overlap():
    d = distribution([1,2,3,5,7,9,11])
    c = Config(c_rule=2)
    p = prepare(d,c)
    result = run_exact(p,c)
    assert result.selected_intervals[0].occurrences == (1,3,5,7,9,11)
    assert result.residual == {2}
    assert result.representation_cost == 3


def test_dynamic_example():
    d = distribution([1,3,5,7,11,13,15,17,19])
    c = Config(c_rule=2)
    hc = construct_hole_prefix(construct_residue_classes(d,[2])[2,1])
    first = best_hole_interval(hc,d.D,c)
    second = best_hole_interval(hc,{11,13,15,17,19},c)
    assert first.interval.tau == 1 and first.interval.last == 19 and first.gain == 6
    assert second.interval.tau == 11 and second.interval.last == 19 and second.gain == 3
    assert hc.H == (0,0,0,0,1,1,1,1,1)


def test_minimum_counts_covered_too():
    d = distribution([1,3,5])
    hc = construct_hole_prefix(construct_residue_classes(d,[2])[2,1])
    c = Config(c_rule=0)
    s = best_hole_interval(hc,{5},c)
    assert s.interval.actual_count == 3 and s.gain == 1
    assert s.interval.occurrences == (1,3,5)


def test_sparse_search_matches_brute_force():
    rng = random.Random(42)
    for _ in range(500):
        p = rng.randint(1,5)
        x = tuple(1+p*t for t in sorted(rng.sample(range(25),rng.randint(2,12))))
        d = distribution(x)
        c = Config(r_min=rng.randint(2,5),c_rule=rng.randint(0,6),c_hole=rng.randint(0,3),c_point=rng.randint(1,4))
        R = {t for t in x if rng.choice([True,False])}
        hc = construct_hole_prefix(construct_residue_classes(d,[p])[p,1])
        search = best_hole_interval(hc,R,c)
        brute = []
        for j in range(len(x)):
            for i in range(j-c.r_min+2):
                I = Interval(d,p,1,x[i:j+1])
                brute.append((I.gain(R,c),i,j))
        if not brute:
            assert search is None
        else:
            winner = max(brute,key=lambda item:item[0])
            assert (search.gain,search.i,search.j) == winner
            assert search.interval.hole_count == len(search.interval.holes)


def test_end_to_end_and_cost_invariants():
    c = Config()
    a = construct_G(example_matrix(),c.b)
    d = construct_D(a,'diagonal')[1,'diagonal',2]
    p = prepare(d,c)
    e,h = run_exact(p,c),run_holes(p,c)
    assert h.coverage == 1 and h.hole_count == 1 and h.representation_cost == 6
    assert e.coverage == 6/9 and e.representation_cost == 8
    for result in (e,h):
        assert result.covered | result.residual == d.D
        assert not result.covered & result.residual
        assert isclose(result.baseline_cost-result.representation_cost,sum(s.gain for s in result.selected))
        assert all(s.gain>0 for s in result.selected)


def test_matrix_market_and_mat(tmp_path):
    from scipy.io import mmwrite,savemat
    A = example_matrix()
    for name in ('sample.mtx','sample.mat'):
        path = tmp_path/name
        if path.suffix=='.mtx': mmwrite(path,A)
        else: savemat(path,{'Problem':{'A':A}})
        loaded = load_matrix(path)
        assert (loaded.tocsr()!=A.tocsr()).nnz==0


def test_config():
    for kwargs in ({'b':0},{'r_min':1},{'c_point':0},{'c_hole':-1},{'p_max':0}):
        with pytest.raises(ValueError): Config(**kwargs)


def test_full_dynamic_greedy_against_all_endpoint_pairs():
    rng = random.Random(2026)
    for _ in range(80):
        d = distribution(sorted(rng.sample(range(1,26),rng.randint(3,14))))
        c = Config(r_min=3,c_rule=rng.randint(0,4),c_hole=rng.randint(0,2))
        prepared = prepare(d,c)
        result = run_holes(prepared,c)
        R = set(d.positions)
        for selection in result.selected:
            gains = []
            for hc in prepared.hole_classes.values():
                cls = hc.residue_class
                x = cls.positions
                for j in range(len(x)):
                    for i in range(j-c.r_min+2):
                        I = Interval(d,cls.p,cls.a,x[i:j+1])
                        gains.append(I.gain(R,c))
            assert selection.gain == max(gains)
            R.difference_update(selection.interval.occurrences)
        assert R == result.residual
        for hc in prepared.hole_classes.values():
            search = best_hole_interval(hc,R,c)
            assert search is None or search.gain <= 0
        assert isclose(result.baseline_cost-result.representation_cost,sum(s.gain for s in result.selected))
