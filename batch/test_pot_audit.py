"""Tests for batch/pot_audit.py on small synthetic flat CAFs."""
import csv
import os
import sys

import numpy as np
import pytest

uproot = pytest.importorskip('uproot')
sys.path.insert(0, os.path.dirname(__file__))
import pot_audit as PA  # noqa: E402

HERE = os.path.dirname(__file__)


def write_caf(path, run, subruns, nev=3, pot_per_subrun=1e17, spills_per_event=2, hist=True):
    """One flat CAF: `nev` events per subrun, POT on the first event of each subrun."""
    r, s, e, pot, first, nbnb = [], [], [], [], [], []
    for sr in subruns:
        for k in range(nev):
            r.append(run); s.append(sr); e.append(100 * sr + k)
            first.append(k == 0); pot.append(pot_per_subrun if k == 0 else 0.0)
            nbnb.append(spills_per_event)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with uproot.recreate(path) as f:
        f['recTree'] = {'rec.hdr.run': np.array(r, np.uint32), 'rec.hdr.subrun': np.array(s, np.uint32),
                        'rec.hdr.evt': np.array(e, np.uint32), 'rec.hdr.pot': np.array(pot, np.float32),
                        'rec.hdr.first_in_subrun': np.array(first, np.bool_),
                        'rec.hdr.nbnbinfo': np.array(nbnb, np.uint32),
                        'rec.hdr.ismc': np.zeros(len(r), np.bool_)}
        if hist:
            f['TotalPOT'] = (np.array([pot_per_subrun * len(subruns)]), np.array([0.0, 1.0]))
            f['TotalEvents'] = (np.array([float(len(r))]), np.array([0.0, 1.0]))


def test_clean_sample_sums_agree(tmp_path):
    write_caf(str(tmp_path / 'a/1/f1.root'), 10, [1, 2])
    write_caf(str(tmp_path / 'a/2/f2.root'), 11, [1])
    r = PA.audit('s', [str(p) for p in tmp_path.glob('a/*/*.root')], str(tmp_path / 'out'))
    assert r['events'] == 9 and r['unique'] == 9 and r['dup'] == 0 and r['multi'] == 0
    assert r['pot_hdr'] == pytest.approx(3e17, rel=1e-6)
    assert r['pot_hist'] == pytest.approx(3e17, rel=1e-6)
    assert r['spills'] == 18


def test_reprocessed_copy_is_caught(tmp_path, capsys):
    write_caf(str(tmp_path / 'a/v1/f.root'), 10, [1, 2])
    write_caf(str(tmp_path / 'a/v2/f.root'), 10, [1, 2])  # same subruns in a second directory
    r = PA.audit('s', [str(p) for p in tmp_path.glob('a/*/*.root')], str(tmp_path / 'out'))
    assert r['dup'] == 6 and r['multi'] == 2
    assert r['pot_hdr'] == pytest.approx(4e17, rel=1e-6)  # POT doubles along with the events
    out = capsys.readouterr().out
    assert 'occur in more than one directory' in out and 'subruns in >1 file 2' in out
    assert r['dup_pot'] == pytest.approx(2e17, rel=1e-6) and '1 later files are complete copies' in out


def test_partial_event_collision_is_not_a_copy(tmp_path, capsys):
    write_caf(str(tmp_path / 'a/1/f1.root'), 10, [1, 2])
    write_caf(str(tmp_path / 'a/2/f2.root'), 10, [2, 3])   # shares subrun 2 only
    r = PA.audit('s', [str(p) for p in tmp_path.glob('a/*/*.root')], str(tmp_path / 'out'))
    assert r['dup'] == 3 and r['dup_pot'] == 0.0
    assert '0 later files are complete copies' in capsys.readouterr().out
    rows = list(csv.DictReader(open(tmp_path / 'out/s_dup_files.csv')))
    assert len(rows) == 1 and rows[0]['shared_events'] == '3'


def test_per_run_fraction(tmp_path, capsys):
    write_caf(str(tmp_path / 'a/1/f.root'), 10, [1, 2])           # 2e17 of run 10
    full = {10: (2e18, None), 11: (1e18, None)}                    # run 11 absent from the sample
    PA.audit('onbeam', [str(tmp_path / 'a/1/f.root')], str(tmp_path / 'out'), full)
    rows = list(csv.DictReader(open(tmp_path / 'out/onbeam_runs.csv')))
    assert float(rows[0]['pot_fraction']) == pytest.approx(0.1, rel=1e-6)
    assert '1 full runs absent from the sample' in capsys.readouterr().out


def test_missing_header_is_reported_not_fatal(tmp_path, capsys):
    p = str(tmp_path / 'bad.root')
    with uproot.recreate(p) as f:
        f['recTree'] = {'x': np.arange(3)}
    write_caf(str(tmp_path / 'good.root'), 10, [1])
    r = PA.audit('s', [p, str(tmp_path / 'good.root')], str(tmp_path / 'out'))
    assert r['events'] == 3
    assert 'unreadable 1' in capsys.readouterr().out


def test_samples_from_real_toml():
    path = os.path.join(HERE, '..', 'selection', 'toml', 'gOre_1g1p_signal_osc_run2.toml')
    pairs = dict(PA.samples_from_toml(path))
    assert {'cv', 'offbeam', 'onbeam', 'dirt'} <= set(pairs)
    assert 'onbeam_run4' not in pairs                                # disabled samples are skipped
    assert pairs['onbeam'].endswith('icarus_run2_onbeam_10p/*/*/*.root')


def test_good_runs_parsed_from_real_header():
    good = PA.good_runs_from_header(os.path.join(HERE, '..', 'selection', 'include', 'utilities.h'))
    assert len(good) == 229 and 9301 in good and 10097 in good
    assert 9435 not in good                                          # commented out in the array


def test_good_run_exposure_for_data_only(tmp_path, capsys):
    write_caf(str(tmp_path / 'd/1/f.root'), 10, [1, 2])             # good run: 2e17, 12 spills
    write_caf(str(tmp_path / 'd/2/f.root'), 11, [1])                # bad run:  1e17,  6 spills
    r = PA.audit('onbeam', [str(p) for p in tmp_path.glob('d/*/*.root')], str(tmp_path / 'out'), good={10, 12})
    out = capsys.readouterr().out
    assert r['good_frac'] == pytest.approx(6 / 9)
    assert '1/2 sample runs are in the 2-run list; 1 listed runs absent' in out
    assert 'POT 2e+17 (66.67%)' in out and 'spills 12 (66.67%)' in out and '11:3' in out
    rows = list(csv.DictReader(open(tmp_path / 'out/onbeam_runs.csv')))
    assert [row['good_run'] for row in rows] == ['1', '0']


def test_parallel_matches_serial_and_notree_pot_reported(tmp_path, capsys):
    write_caf(str(tmp_path / 'a/1/f1.root'), 10, [1, 2])
    write_caf(str(tmp_path / 'a/2/f2.root'), 11, [1])
    empty = str(tmp_path / 'a/3/f3.root')                            # job with no events: POT but no tree
    with uproot.recreate(empty) as f:
        f['TotalPOT'] = (np.array([5e16]), np.array([0.0, 1.0]))
    files = [str(p) for p in tmp_path.glob('a/*/*.root')]
    r1 = PA.audit('s', files, str(tmp_path / 'o1'))
    out = capsys.readouterr().out
    r4 = PA.audit('s', files, str(tmp_path / 'o4'), jobs=4)
    keys = ('events', 'unique', 'pot_hdr', 'spills')
    assert {k: r1[k] for k in keys} == {k: r4[k] for k in keys}
    assert '1 files have no recTree; 1 of them carry TotalPOT summing to 5e+16' in out
