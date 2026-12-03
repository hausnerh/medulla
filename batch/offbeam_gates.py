#!/usr/bin/env python3
"""Good-run data exposure for the selection output: on-beam POT/livetime and off-beam gates.

Usage: offbeam_gates.py EXPOSURE_ROOT SELECTION_ROOT

EXPOSURE_ROOT is the merged output of selection/toml/gOre_osc_run2_data_exposure.toml
(a one-row-per-event `events` tree per data sample, good runs only). SELECTION_ROOT
is the merged selection output whose data exposure is to be filled.

Why: the selection trees apply `data_quality_cut` (Run 2 good-run list) with
decrements_exposure = true, so medulla writes the good-run POT and livetime into
each <tree>_exposure tree. The per-sample POT/Livetime histograms, which spineplot
and the batch scripts normalize with, still hold the header totals of every run.
The good-run values printed here are written into those histograms by
run_cc_sideband.sh, so the data events and the data exposure cover the same runs.

medulla's data "Livetime" is a gate count (len(bnbinfo) + noffbeambnb + ...);
on-beam it is the BNB spill count. The ReCAF2026 off-beam files have neither,
so the off-beam gates are recovered as sum(gate_delta) (gates since the
previous trigger of the same type). Checks before numbers are printed:
  * every <tree>_exposure tree of a sample has the same rows, POT and livetime
    (all trees share the same event-level cuts);
  * every data sample has the same number of events here as in the selection's
    <tree>_exposure trees (both runs saw the same files and the same good runs);
  * on-beam sum(gate_delta) agrees with the on-beam good-run livetime of the
    selection (same unit as the off-beam number) to 5%.
For MC, sum(<tree>_exposure pot) is compared with the POT histogram and only
reported (files with POT but no events count in the histogram alone).
Last lines on success: "ONBEAM_POT <v>", "ONBEAM_LIVETIME <v>", "OFFBEAM_LIVETIME <v>".
Exit 2 if a check fails.
"""
import sys

import numpy as np
import uproot

BRANCHES = ['gate_delta', 'nbnb', 'noffbeambnb', 'unfolded_nbnb', 'is_first_in_subrun']
ONBEAM_TOL = 0.05
AGREE = 1e-9


def selection_info(f, s):
    """Header histograms and the (common) sums of the sample's <tree>_exposure trees."""
    d = f['events/' + s]
    names = {k.split(';')[0] for k in d.keys(recursive=False)}
    info = {'POT': d['POT'].values()[0] if 'POT' in names else None,
            'Livetime': d['Livetime'].values()[0] if 'Livetime' in names else None,
            'n': None, 'pot': None, 'livetime': None, 'agree': True, 'trees': []}
    rows = []
    for e in sorted(n for n in names if n.endswith('_exposure')):
        a = d[e].arrays(['pot', 'livetime'], library='np')
        rows.append((e, len(a['pot']), float(a['pot'].sum()), float(a['livetime'].sum())))
    if rows:
        _, info['n'], info['pot'], info['livetime'] = rows[0]
        info['trees'] = rows
        info['agree'] = all(n == info['n'] and np.isclose(p, info['pot'], rtol=AGREE, atol=0)
                            and np.isclose(lt, info['livetime'], rtol=AGREE, atol=0) for _, n, p, lt in rows)
    return info


def ratio(a, b):
    return a / b if a is not None and b else float('nan')


def main():
    if len(sys.argv) != 3:
        print(__doc__); return 1
    fe, fs = uproot.open(sys.argv[1]), uproot.open(sys.argv[2])
    ok, sums, sel = True, {}, {}
    for s in sorted({k.split(';')[0] for k in fs['events'].keys(recursive=False)}):
        sel[s] = info = selection_info(fs, s)
        if not info['agree']:
            print(f"  FAIL {s}: the <tree>_exposure trees disagree:")
            for e, n, p, lt in info['trees']:
                print(f"    {e}: rows={n} pot={p:.10g} livetime={lt:.10g}")
            ok = False
    for s in sorted({k.split(';')[0] for k in fe['events'].keys(recursive=False)}):
        t = fe[f'events/{s}/events']
        keys = set(t.keys())
        # medulla writes event-scope branches as event_<name>; accept either.
        names = {b: (f'event_{b}' if f'event_{b}' in keys else b) for b in BRANCHES}
        ids = [k for k in ('Run', 'Subrun', 'Evt') if k in keys]
        raw = t.arrays(list(names.values()) + ids, library='np')
        a = {b: raw[names[b]] for b in BRANCHES}
        n = len(a['gate_delta'])
        nuniq = len(set(zip(*(raw[k] for k in ids)))) if len(ids) == 3 else n
        gd = a['gate_delta']
        sums[s] = gd.sum()
        info = sel.get(s, {'n': None, 'POT': None, 'Livetime': None, 'pot': None, 'livetime': None})
        print(f"{s:9s} events={n} (unique {nuniq}) sum(gate_delta)={gd.sum():.6g} "
              f"[min {gd.min():.0f} median {np.median(gd):.0f} max {gd.max():.0f}, <=0: {(gd <= 0).sum()}] "
              f"sum(nbnb)={a['nbnb'].sum():.6g} sum(unfolded_nbnb)={a['unfolded_nbnb'].sum():.6g} "
              f"sum(noffbeambnb)={a['noffbeambnb'].sum():.6g} subruns={int(a['is_first_in_subrun'].sum())}")
        print(f"{'':9s} selection: header POT={info['POT']} Livetime={info['Livetime']}; "
              f"<tree>_exposure rows={info['n']} pot={info['pot']} livetime={info['livetime']}")
        if nuniq != n:
            print(f"  WARN {s}: {n - nuniq} duplicate (Run, Subrun, Evt) rows — a file may be listed twice")
        if info['n'] is not None and info['n'] != n:
            print(f"  FAIL {s}: {n} events here vs {info['n']} in the selection — the two runs did not process "
                  f"the same files, or not the same good-run cut")
            ok = False
    for s, info in sorted(sel.items()):
        if s in sums or info['pot'] is None:
            continue
        r = ratio(info['pot'], info['POT'])
        flag = '' if np.isclose(r, 1, rtol=1e-6) else '  <- differs: POT in files with no events, or a cut on MC'
        print(f"{s:9s} MC: sum(<tree>_exposure pot) / POT histogram = {r:.6f}{flag}")
    if 'offbeam' not in sums or sums['offbeam'] <= 0:
        print("  FAIL: no off-beam gates (sum(gate_delta) <= 0)"); ok = False
    on = sel.get('onbeam')
    if on is None or not on['livetime'] or not on['pot']:
        print("  FAIL: no on-beam <tree>_exposure POT/livetime in the selection"); ok = False
    else:
        print(f"onbeam good-run fraction of the header: POT {ratio(on['pot'], on['POT']):.4f}, "
              f"livetime {ratio(on['livetime'], on['Livetime']):.4f}")
        r = sums.get('onbeam', 0) / on['livetime']
        print(f"onbeam cross-check: sum(gate_delta) / selection good-run livetime = {r:.4f}")
        if abs(r - 1) > ONBEAM_TOL:
            print(f"  FAIL: on-beam gate_delta disagrees with the spill-info gate count by more than {ONBEAM_TOL:.0%} "
                  f"— gate_delta is not the same unit as Livetime here; do not use it for off-beam")
            ok = False
    if not ok:
        return 2
    print(f"ONBEAM_POT {on['pot']:.10g}")
    print(f"ONBEAM_LIVETIME {on['livetime']:.10g}")
    print(f"OFFBEAM_LIVETIME {sums['offbeam']:.10g}")
    return 0


if __name__ == '__main__':
    sys.exit(main())
