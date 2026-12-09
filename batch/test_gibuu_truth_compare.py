"""Tests for gibuu_truth_compare.py on synthetic flat CAFs with the real branch layout."""
import math
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(__file__))
import gibuu_truth_compare as G  # noqa: E402

ak = pytest.importorskip('awkward')
uproot = pytest.importorskip('uproot')

FV, AV_ONLY, OUTSIDE = (100.0, 0.0, 0.0), (65.0, 0.0, 0.0), (0.0, 0.0, 0.0)
GAMMA = (22, 0.100, 0)                              # 100 MeV photon
SOFT_GAMMA = (22, 0.020, 0)                         # below the 25 MeV threshold
PROTON = (2212, (938.2720813 + 100) / 1000, 0)      # KE 100 MeV
PI0 = (111, 0.300, 0)
PIP = (211, (139.57039 + 100) / 1000, 0)
ELECTRON = (11, 0.200, 0)
MUON = (13, 0.500, 0)


def nu(iscc=False, resnum=-1, mode=1, vtx=FV, prims=(), w=1.0, E=1.0):
    return dict(iscc=iscc, resnum=resnum, mode=mode, vtx=vtx, prims=list(prims), w=w, E=E)


def write(path, events, pot, run=1, first_evt=1):
    jag = lambda f, dt: ak.values_astype(ak.Array([[f(n) for n in ev] for ev in events]), dt)  # noqa: E731
    prim = lambda i, dt: ak.values_astype(ak.Array([[p[i] for n in ev for p in n['prims']] for ev in events]), dt)  # noqa: E731
    tree = {
        'rec.hdr.run': np.full(len(events), run, dtype=np.int32),
        'rec.hdr.subrun': np.ones(len(events), dtype=np.int32),
        'rec.hdr.evt': np.arange(first_evt, first_evt + len(events), dtype=np.int32),
        'rec.mc.nu.iscc': jag(lambda n: n['iscc'], np.bool_),
        'rec.mc.nu.pdg': jag(lambda n: 14, np.int32),
        'rec.mc.nu.E': jag(lambda n: n['E'], np.float32),
        'rec.mc.nu.genie_mode': jag(lambda n: n['mode'], np.int32),
        'rec.mc.nu.resnum': jag(lambda n: n['resnum'], np.int32),
        'rec.mc.nu.genweight': jag(lambda n: n['w'], np.float32),
        'rec.mc.nu.position.x': jag(lambda n: n['vtx'][0], np.float32),
        'rec.mc.nu.position.y': jag(lambda n: n['vtx'][1], np.float32),
        'rec.mc.nu.position.z': jag(lambda n: n['vtx'][2], np.float32),
        'rec.mc.nu.prim..length': jag(lambda n: len(n['prims']), np.int32),
        'rec.mc.nu.prim.pdg': prim(0, np.int32),
        'rec.mc.nu.prim.genE': prim(1, np.float32),
        'rec.mc.nu.prim.start_process': prim(2, np.int32),
    }
    with uproot.recreate(path) as f:
        f['recTree'] = tree
        f['TotalPOT'] = (np.array([pot]), np.array([0.0, 1.0]))
    return str(path)


GENIE_EVENTS = [
    [nu(resnum=0, prims=[GAMMA, PROTON])],                       # 0 NC Δ→Nγ 1γ1p
    [nu(resnum=0, prims=[GAMMA, PROTON, PROTON])],               # 1 other p
    [nu(resnum=-1, prims=[GAMMA, PROTON])],                      # 2 other NC 1γ
    [nu(resnum=0, prims=[PI0, PROTON])],                         # 3 NC π0 (Δ)
    [nu(resnum=0, prims=[SOFT_GAMMA, PROTON])],                  # 6 other NC (photon below threshold)
    [nu(iscc=True, prims=[ELECTRON])],                           # 7 CC νe
    [nu(iscc=True, vtx=AV_ONLY, prims=[MUON]),                   # 8 in the AV, not the FV
     nu(resnum=0, vtx=OUTSIDE, prims=[GAMMA, PROTON])],          # outside the AV: never counted
]

GIBUU_EVENTS = [
    [nu(mode=2, resnum=-1, prims=[GAMMA, PROTON], w=2.0)],       # Δ by GiBUU mode -> 0
    [nu(mode=33, resnum=0, prims=[GAMMA, PROTON], w=math.nan)],  # resnum 0 ignored -> 2; NaN weight -> 1
    [nu(mode=2, prims=[GAMMA, PIP], w=-1.0)],                    # NC π± -> 5; negative weight -> 1
]


def test_categories_match_the_signal_config_order(tmp_path):
    cols, info = G.load([write(tmp_path / 'genie.root', GENIE_EVENTS, 1e20)], 'genie', 1)
    assert list(cols['cat']) == [0, 1, 2, 3, 6, 7, 8, 0]
    assert list(cols['fv']) == [True] * 6 + [False, False]
    assert list(cols['av']) == [True] * 7 + [False]
    assert info['neutrinos'] == 8 and info['events'] == 7 and info['guarded'] == 0
    av = G.rates(cols, info['pot'], 'av')
    fv = G.rates(cols, info['pot'], 'fv')
    assert av[0] == (1, 1.0, 1.0)          # the 1γ1p neutrino outside the AV is not counted
    assert av[8][0] == 1 and fv[8][0] == 0


def test_gibuu_uses_its_mode_and_weight(tmp_path):
    cols, info = G.load([write(tmp_path / 'gibuu.root', GIBUU_EVENTS, 2e20)], 'gibuu', 1)
    assert list(cols['cat']) == [0, 2, 5]
    assert list(cols['w']) == [2.0, 1.0, 1.0] and info['guarded'] == 2
    fv = G.rates(cols, info['pot'], 'fv')
    assert fv[0][1] == pytest.approx(1.0) and fv[0][2] == pytest.approx(1.0)   # 2.0 weight x 1e20/2e20
    assert fv[2][1] == pytest.approx(0.5)


def test_photon_energy_and_proton_ke_columns(tmp_path):
    cols, _ = G.load([write(tmp_path / 'genie.root', GENIE_EVENTS[:1], 1e20)], 'genie', 1)
    assert cols['gamma_E'][0] == pytest.approx(100.0, rel=1e-5)
    assert cols['proton_KE'][0] == pytest.approx(100.0, rel=1e-3)


def test_repeated_events_stop_the_run(tmp_path):
    a = write(tmp_path / 'a.root', GENIE_EVENTS[:2], 1e20)
    b = write(tmp_path / 'b.root', GENIE_EVENTS[:2], 1e20)      # same (run, subrun, evt) keys
    with pytest.raises(SystemExit, match='repeated'):
        G.load([a, b], 'genie', 1)
    with pytest.raises(SystemExit, match='more than once'):
        G.load([a, a], 'genie', 1)


def test_repeat_report_separates_copies_from_shared_keys(tmp_path):
    a = write(tmp_path / 'a.root', GENIE_EVENTS[:3], 1e20)
    copy = write(tmp_path / 'copy.root', GENIE_EVENTS[:2], 1e20)                 # same events, same keys
    other = write(tmp_path / 'other.root', [[nu(E=2.5, prims=[GAMMA])], [nu(E=3.0, prims=[GAMMA])]], 1e20, first_evt=3)  # key 3: a different event
    with pytest.raises(SystemExit) as e:
        G.load([a, copy, other], 'genie', 1, str(tmp_path), keys_only=True)
    msg = str(e.value)
    assert '3 repeated' in msg
    assert 'identical truth content (double processing): 2 keys' in msg
    assert 'different truth content (distinct events sharing a key): 1 keys' in msg
    report = (tmp_path / 'genie_repeated_keys.txt').read_text()
    assert '2 keys, 2 identical:' in report and '1 keys, 0 identical:' in report
    assert str(copy) in report and str(other) in report


def test_distinct_events_on_a_shared_key_are_kept(tmp_path):
    a = write(tmp_path / 'a.root', GENIE_EVENTS[:3], 1e20)
    other = write(tmp_path / 'other.root', [[nu(E=2.5, prims=[GAMMA])], [nu(E=3.0, prims=[GAMMA])]], 1e20, first_evt=3)
    cols, info = G.load([a, other], 'genie', 1, str(tmp_path))
    assert info['events'] == 5 and info['shared_keys'] == 1 and len(cols['cat']) == 5
    assert (tmp_path / 'genie_repeated_keys.txt').exists()


def test_nan_vertex_is_an_error(tmp_path):
    p = write(tmp_path / 'nan.root', [[nu(vtx=(math.nan, 0.0, 0.0), prims=[GAMMA])]], 1e20)
    with pytest.raises(RuntimeError, match='NaN true vertex'):
        G.read_file(p, 'genie')
    with pytest.raises(RuntimeError, match='NaN true vertex'):
        G.read_keys(p, 'genie')


def test_keys_only_reads_no_truth_and_writes_no_tables(tmp_path):
    g = write(tmp_path / 'genie.root', GENIE_EVENTS, 1e20)
    b = write(tmp_path / 'gibuu.root', GIBUU_EVENTS, 1e20)
    out = tmp_path / 'out'
    assert G.main(['--genie', g, '--gibuu', b, '--jobs', '1', '--out', str(out), '--keys-only']) == 0
    assert not (out / 'truth_summary.txt').exists()


def test_missing_branch_is_an_error(tmp_path):
    p = str(tmp_path / 'x.root')
    with uproot.recreate(p) as f:
        f['recTree'] = {'rec.hdr.run': np.ones(1, dtype=np.int32)}
        f['TotalPOT'] = (np.array([1.0]), np.array([0.0, 1.0]))
    with pytest.raises(RuntimeError, match='missing branches'):
        G.read_file(p, 'genie')


def test_end_to_end_with_list_file(tmp_path):
    g = write(tmp_path / 'genie.root', GENIE_EVENTS, 1e20)
    b1 = write(tmp_path / 'gibuu1.root', GIBUU_EVENTS[:2], 1e20, first_evt=1)
    b2 = write(tmp_path / 'gibuu2.root', GIBUU_EVENTS[2:], 1e20, first_evt=10)
    lst = tmp_path / 'gibuu.list'
    lst.write_text(f'{b1}\n{b2}\n')
    out = tmp_path / 'out'
    assert G.main(['--genie', g, '--gibuu', f'@{lst}', '--jobs', '2', '--out', str(out)]) == 0
    csv = (out / 'truth_rates.csv').read_text().splitlines()
    row = next(r.split(',') for r in csv if r.startswith('fv,0,'))
    assert float(row[4]) == pytest.approx(1.0) and float(row[7]) == pytest.approx(1.0)   # 2.0 x 1e20/2e20
    assert float(row[9]) == pytest.approx(1.0)
    text = (out / 'truth_summary.txt').read_text()
    assert 'weights set to 1 (NaN/<=0): 2' in text
    assert 'Other NC 1γ: 33: 0.500' in text
    for stem, *_ in G.PLOTS:
        assert (out / f'{stem}.png').exists()


def test_stride_reads_every_nth_file_and_its_pot(tmp_path):
    g = write(tmp_path / 'genie.root', GENIE_EVENTS, 1e20)
    b1 = write(tmp_path / 'gibuu1.root', GIBUU_EVENTS[:2], 1e20, first_evt=1)
    b2 = write(tmp_path / 'gibuu2.root', GIBUU_EVENTS[2:], 3e20, first_evt=10)
    out = tmp_path / 'out'
    assert G.main(['--genie', g, '--gibuu', b1, b2, '--gibuu-stride', '2', '--jobs', '1',
                   '--out', str(out), '--no-plots']) == 0
    text = (out / 'truth_summary.txt').read_text()
    assert 'gibuu  files 1  events 2  neutrinos 2  POT 1.0000e+20' in text
