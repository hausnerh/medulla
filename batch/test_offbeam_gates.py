"""Tests for batch/offbeam_gates.py on small synthetic selection and exposure outputs."""
import os
import sys

import numpy as np
import pytest

uproot = pytest.importorskip('uproot')
sys.path.insert(0, os.path.dirname(__file__))
import offbeam_gates as OG  # noqa: E402

H = lambda v: (np.array([float(v)]), np.array([0.0, 1.0]))  # noqa: E731  single-bin exposure histogram


def exposure_tree(n, pot_each, lt_each):
    return {'pot': np.full(n, pot_each, np.float64), 'livetime': np.full(n, lt_each, np.float64)}


def write_selection(path, on_trees=None, on_hist=(2e17, 100), mc_pot=(1e20, 1e20)):
    """onbeam: 8 good-run events (POT 2e16, 10 spills each) of a 10-event header; offbeam: 5 events, no gates."""
    with uproot.recreate(path) as f:
        f['events/onbeam/POT'], f['events/onbeam/Livetime'] = H(on_hist[0]), H(on_hist[1])
        for name, t in (on_trees or {'a_exposure': exposure_tree(8, 2e16, 10),
                                     'b_exposure': exposure_tree(8, 2e16, 10)}).items():
            f[f'events/onbeam/{name}'] = t
        f['events/offbeam/POT'], f['events/offbeam/Livetime'] = H(0), H(0)
        f['events/offbeam/a_exposure'] = exposure_tree(5, 0, 0)
        f['events/cv/POT'], f['events/cv/Livetime'] = H(mc_pot[0]), H(0)
        f['events/cv/a_exposure'] = exposure_tree(4, mc_pot[1] / 4, 0)


def write_exposure(path, on_gates=10, n_on=8, n_off=5):
    with uproot.recreate(path) as f:
        for s, n, g in (('onbeam', n_on, on_gates), ('offbeam', n_off, 300)):
            f[f'events/{s}/events'] = {
                'event_gate_delta': np.full(n, g, np.float64), 'event_nbnb': np.zeros(n),
                'event_noffbeambnb': np.zeros(n), 'event_unfolded_nbnb': np.zeros(n),
                'event_is_first_in_subrun': np.zeros(n), 'Run': np.full(n, 9000, np.int32),
                'Subrun': np.ones(n, np.int32), 'Evt': np.arange(n, dtype=np.int32)}


def run(tmp_path, capsys, **kw):
    sel, exp = str(tmp_path / 'sel.root'), str(tmp_path / 'exp.root')
    write_selection(sel, **{k: v for k, v in kw.items() if k in ('on_trees', 'on_hist', 'mc_pot')})
    write_exposure(exp, **{k: v for k, v in kw.items() if k in ('on_gates', 'n_on', 'n_off')})
    sys.argv = ['offbeam_gates.py', exp, sel]
    rc = OG.main()
    return rc, capsys.readouterr().out


def values(out):
    return {l.split()[0]: float(l.split()[1]) for l in out.splitlines()
            if l.split() and l.split()[0] in ('ONBEAM_POT', 'ONBEAM_LIVETIME', 'OFFBEAM_LIVETIME')}


def test_good_run_exposure_comes_from_the_exposure_trees(tmp_path, capsys):
    rc, out = run(tmp_path, capsys)
    assert rc == 0
    v = values(out)
    assert v['ONBEAM_POT'] == pytest.approx(1.6e17) and v['ONBEAM_LIVETIME'] == 80 and v['OFFBEAM_LIVETIME'] == 1500
    assert 'good-run fraction of the header: POT 0.8000, livetime 0.8000' in out
    assert 'MC: sum(<tree>_exposure pot) / POT histogram = 1.000000' in out and 'differs' not in out


def test_disagreeing_exposure_trees_fail(tmp_path, capsys):
    trees = {'a_exposure': exposure_tree(8, 2e16, 10), 'b_exposure': exposure_tree(10, 2e16, 10)}  # b without the cut
    rc, out = run(tmp_path, capsys, on_trees=trees)
    assert rc == 2 and 'FAIL onbeam: the <tree>_exposure trees disagree' in out and not values(out)


def test_exposure_run_without_the_good_run_cut_fails(tmp_path, capsys):
    rc, out = run(tmp_path, capsys, n_on=10)                          # exposure run kept the bad-run events
    assert rc == 2 and '10 events here vs 8 in the selection' in out


def test_onbeam_gates_checked_against_good_run_livetime(tmp_path, capsys):
    rc, out = run(tmp_path, capsys, on_gates=12)                      # 96 gates vs 80 good-run spills
    assert rc == 2 and 'sum(gate_delta) / selection good-run livetime = 1.2000' in out


def test_mc_histogram_with_extra_pot_is_reported(tmp_path, capsys):
    rc, out = run(tmp_path, capsys, mc_pot=(1.01e20, 1e20))           # POT from files with no events
    assert rc == 0 and '0.990099  <- differs' in out
