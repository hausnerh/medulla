#!/usr/bin/env python3
"""
POT / spill / uniqueness audit of flat-CAF samples, from metadata only.

Reads the header branches (run, subrun, event, POT, first-in-subrun, spill
counts) and the per-file TotalPOT / TotalEvents histograms. It never reads
reconstructed or truth quantities and runs no selection, so it can be pointed
at any sample we are allowed to open without unblinding anything. Do NOT point
it at the full (blinded) on-beam data: compare against an external per-run POT
list instead (--full-run-pot).

For each sample (a name and a glob, as in the selection tomls) it reports:
  files       how many, and basenames that occur in more than one directory
  events      total and unique (run, subrun, event); duplicates mean the same
              events are processed twice (overstated MC statistics, or data
              counted twice)
  subruns     unique (run, subrun), and subruns that appear in more than one
              file (a file reprocessed into two directories)
  POT         two independent sums: sum of rec.hdr.pot over first-in-subrun
              events, and sum of the TotalPOT histograms; they should agree
  spills      sum of rec.hdr.nbnbinfo (on-beam) / noffbeambnb (off-beam)
  POT/event   and POT/spill, to compare with the production's settings
and writes <out>/<sample>_runs.csv (per run: events, subruns, POT, spills).
With --full-run-pot RUNS.csv (columns run,pot[,spills]: the full-run exposure
from the beam files / run DB, not the blinded CAFs) it adds the fraction of
each run's POT that the sample holds: a 10% random sample evenly spread over
the run should give ~0.10 for every run, while a sample of whole runs gives
0 or 1.

Usage (on the gpvm):
  python batch/pot_audit.py --out /pnfs/icarus/scratch/users/$USER/pot_audit \\
      onbeam_10p='/pnfs/sbn/persistent/users/mueller/osc/icarus/flatcaf/icarus_run2_onbeam_10p/*/*/*.root' \\
      cvmc='/pnfs/sbn/persistent/users/mueller/osc/icarus/flatcaf/icarus_run2_cvmc/*/*/*.root'
  (--samples-from selection/toml/gOre_1g1p_signal_osc_run2.toml takes every enabled [[sample]])
"""
import argparse
import csv
import glob
import os
import re
import sys
from collections import defaultdict

import numpy as np

HDR = {  # canonical name -> accepted leaf names (flat CAF first, then split layouts)
    'run': ('rec.hdr.run', 'hdr.run', 'run'),
    'subrun': ('rec.hdr.subrun', 'hdr.subrun', 'subrun'),
    'evt': ('rec.hdr.evt', 'hdr.evt', 'evt'),
    'pot': ('rec.hdr.pot', 'hdr.pot', 'pot'),
    'first': ('rec.hdr.first_in_subrun', 'hdr.first_in_subrun', 'first_in_subrun'),
    'nbnb': ('rec.hdr.nbnbinfo', 'hdr.nbnbinfo', 'nbnbinfo'),
    'noffbnb': ('rec.hdr.noffbeambnb', 'hdr.noffbeambnb', 'noffbeambnb'),
    'ismc': ('rec.hdr.ismc', 'hdr.ismc', 'ismc'),
}
REQUIRED = ('run', 'subrun', 'evt', 'pot', 'first')


def resolve(keys):
    """Map canonical header names to the tree's branch names (flat or split CAF)."""
    leaf = {}
    for k in keys:
        leaf.setdefault(k.split('/')[-1], k)
    out = {}
    for name, cands in HDR.items():
        for c in cands:
            if c in leaf:
                out[name] = leaf[c]
                break
    return out


def hist_total(f, name):
    for k in f.keys(recursive=False):
        if k.split(';')[0] == name:
            try:
                return float(np.sum(f[k].values()))
            except Exception:
                return None
    return None


def read_file(path):
    import uproot
    with uproot.open(path) as f:
        tname = next((k.split(';')[0] for k in f.keys(recursive=False) if k.split(';')[0] == 'recTree'), None)
        if tname is None:  # say whether the file still carries exposure: POT with no tree is real POT
            raise RuntimeError(f'no recTree (TotalPOT={hist_total(f, "TotalPOT")}, '
                               f'TotalEvents={hist_total(f, "TotalEvents")})')
        t = f[tname]
        br = resolve(t.keys(recursive=True))
        miss = [n for n in REQUIRED if n not in br]
        if miss:
            raise RuntimeError(f'missing header branches {miss}; hdr-like branches: '
                               f'{[k for k in t.keys(recursive=True) if "hdr" in k][:20]}')
        a = t.arrays([br[n] for n in br], library='np')
        d = {n: np.asarray(a[br[n]]) for n in br}
        return d, hist_total(f, 'TotalPOT'), hist_total(f, 'TotalEvents')


def safe_read(path):
    """read_file that returns (result, None) or (None, error) so a pool keeps going past broken files."""
    try:
        return read_file(path), None
    except Exception as e:  # report and carry on: a broken file is itself a finding
        return None, f'{type(e).__name__}: {e}'


def read_all(files, jobs=1):
    """Yield (index, path, result, error) in file order; jobs > 1 reads in parallel processes.

    Opening a file over /pnfs is latency-bound, so parallel reads give a near-linear speed-up.
    """
    if jobs <= 1:
        for i, p in enumerate(files):
            yield (i, p) + safe_read(p)
        return
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(jobs) as ex:
        for i, (p, res) in enumerate(zip(files, ex.map(safe_read, files, chunksize=8))):
            yield (i, p) + res


def good_runs_from_header(path, array='icarus_good_runs_run2'):
    """Run numbers of the C++ good-run array in selection/include/utilities.h (commented-out runs dropped)."""
    text = open(path).read()
    m = re.search(array + r'\s*\{(.*?)\}', text, re.S)
    if not m:
        raise ValueError(f'no {array} in {path}')
    body = re.sub(r'/\*.*?\*/', '', m.group(1))
    body = re.sub(r'//[^\n]*', '', body)
    return {int(x) for x in re.findall(r'\d+', body)}


def audit(name, files, out, full=None, good=None, jobs=1):
    import time
    t0 = time.time()
    files = sorted(files)
    print(f'\n=== {name}: {len(files)} files')
    if not files:
        print('  FAIL: no files match')
        return None
    base = defaultdict(list)
    for p in files:
        base[os.path.basename(p)].append(p)
    dup_base = {b: ps for b, ps in base.items() if len(ps) > 1}
    if dup_base:
        b, ps = next(iter(dup_base.items()))
        print(f'  WARN: {len(dup_base)} file basenames occur in more than one directory, e.g. {b}: {ps}')

    ev_seen, sub_file = {}, defaultdict(set)   # ev_seen: (run,subrun,evt) -> index of first file holding it
    dup_pairs = defaultdict(int)                 # (first file, later file) -> shared events
    file_nev, file_pot = {}, {}
    n_ev = n_dup_ev = 0
    pot_hdr = pot_hist = ev_hist = 0.0
    hist_missing = 0
    spills = offspills = 0.0
    ismc = set()
    runs = defaultdict(lambda: dict(events=0, subruns=set(), pot=0.0, spills=0.0))
    bad = []
    for i, p, res, err in read_all(files, jobs):
        if err is not None:
            bad.append((p, err))
            continue
        d, hp, he = res
        if hp is None:
            hist_missing += 1
        else:
            pot_hist += hp
            ev_hist += he or 0.0
        first = d['first'].astype(bool)
        pot_hdr += float(d['pot'][first].sum())
        file_nev[i] = len(d['run'])
        file_pot[i] = float(d['pot'][first].sum())
        if 'nbnb' in d:
            spills += float(d['nbnb'].sum())
        if 'noffbnb' in d:
            offspills += float(d['noffbnb'].sum())
        if 'ismc' in d:
            ismc.update(np.unique(d['ismc']).tolist())
        for r, s, e in zip(d['run'].tolist(), d['subrun'].tolist(), d['evt'].tolist()):
            key = (r, s, e)
            j = ev_seen.get(key)
            if j is None:
                ev_seen[key] = i
            else:
                n_dup_ev += 1
                dup_pairs[(j, i)] += 1
            sub_file[(r, s)].add(i)
            runs[r]['events'] += 1
            runs[r]['subruns'].add(s)
        for r, pt in zip(d['run'][first].tolist(), d['pot'][first].tolist()):
            runs[r]['pot'] += pt
        if 'nbnb' in d:
            for r, sp in zip(d['run'].tolist(), d['nbnb'].tolist()):
                runs[r]['spills'] += sp
        n_ev += len(d['run'])
        if (i + 1) % 200 == 0:
            dt = time.time() - t0
            rate = (i + 1) / dt
            print(f'  ... {i + 1}/{len(files)} files, {dt / 60:.1f} min, {rate:.1f} files/s, '
                  f'~{(len(files) - i - 1) / rate / 60:.0f} min left', flush=True)

    multi = {k: v for k, v in sub_file.items() if len(v) > 1}
    print(f'  files read {len(files) - len(bad)}, unreadable {len(bad)}')
    notree = [why for _, why in bad if 'no recTree' in why]
    if notree:
        pots = [float(m.group(1)) for w in notree
                for m in [re.search(r'TotalPOT=([-+0-9.eE]+)', w)] if m]
        print(f'  {len(notree)} files have no recTree; {len(pots)} of them carry TotalPOT summing to '
              f'{sum(pots):.6g} ({sum(pots) / pot_hdr if pot_hdr else 0:.3%} of the POT counted above)')
    print(f'  read in {(time.time() - t0) / 60:.1f} min')
    for p, why in bad[:5]:
        print(f'    {p}: {why}')
    print(f'  ismc {sorted(ismc)}')
    print(f'  events {n_ev}, unique (run,subrun,evt) {len(ev_seen)}, duplicates {n_dup_ev}')
    print(f'  runs {len(runs)}, unique (run,subrun) {len(sub_file)}, subruns in >1 file {len(multi)}')
    if multi and ismc == {True}:
        print('    (MC: jobs reuse run/subrun numbers, so this check does not apply; POT is counted per file)')
    elif multi:
        k, v = next(iter(multi.items()))
        print(f'    e.g. run {k[0]} subrun {k[1]} in {len(v)} files, first 3: {[files[j] for j in sorted(v)[:3]]}')
    dup_pot = 0.0
    if dup_pairs:
        whole = [(j, i, n) for (j, i), n in dup_pairs.items() if n == file_nev[i]]
        dup_pot = sum(file_pot[i] for _, i, _ in whole)
        print(f'  duplicated events span {len(dup_pairs)} file pairs; {len(whole)} later files are complete copies '
              f'(their POT {dup_pot:.4g} = {dup_pot / pot_hdr if pot_hdr else 0:.3%} of the total is counted twice)')
        os.makedirs(out, exist_ok=True)
        dpath = os.path.join(out, f'{name}_dup_files.csv')
        with open(dpath, 'w', newline='') as fh:
            w = csv.writer(fh)
            w.writerow(['first_file', 'later_file', 'shared_events', 'later_file_events', 'later_file_pot'])
            for (j, i), n in sorted(dup_pairs.items(), key=lambda kv: -kv[1]):
                w.writerow([files[j], files[i], n, file_nev[i], f'{file_pot[i]:.6g}'])
        print(f'  wrote {dpath}')
    print(f'  POT  sum(hdr.pot, first-in-subrun) = {pot_hdr:.6g}   sum(TotalPOT) = {pot_hist:.6g}'
          f'{f"  ({hist_missing} files without TotalPOT)" if hist_missing else ""}')
    if pot_hist > 0 and pot_hdr > 0 and abs(pot_hdr / pot_hist - 1) > 0.01:
        print(f'  WARN: the two POT sums differ by {pot_hdr / pot_hist - 1:+.2%}')
    if ev_hist:
        print(f'  sum(TotalEvents) = {ev_hist:.6g} (vs {n_ev} recTree entries)')
    if spills:
        print(f'  on-beam spills sum(nbnbinfo) = {spills:.6g}; POT/spill = {pot_hdr / spills:.4g}')
    if offspills:
        print(f'  off-beam spills sum(noffbeambnb) = {offspills:.6g}')
    if n_ev:
        print(f'  POT/event = {pot_hdr / n_ev:.4g}')

    os.makedirs(out, exist_ok=True)
    path = os.path.join(out, f'{name}_runs.csv')
    with open(path, 'w', newline='') as fh:
        w = csv.writer(fh)
        cols = ['run', 'events', 'subruns', 'pot', 'spills'] + (['good_run'] if good is not None else [])
        if full:
            cols += ['full_pot', 'pot_fraction', 'full_spills', 'spill_fraction']
        w.writerow(cols)
        fr = []
        for r in sorted(runs):
            x = runs[r]
            row = [r, x['events'], len(x['subruns']), f'{x["pot"]:.6g}', f'{x["spills"]:.6g}']
            if good is not None:
                row.append(int(r in good))
            if full:
                fp, fs = full.get(r, (None, None))
                pf = x['pot'] / fp if fp else None
                sf = x['spills'] / fs if fs else None
                if pf is not None:
                    fr.append(pf)
                row += [fp, '' if pf is None else f'{pf:.4f}', fs, '' if sf is None else f'{sf:.4f}']
            w.writerow(row)
    print(f'  wrote {path}')
    if full:
        fr = np.array(fr)
        in_full = sum(1 for r in runs if r in full)
        absent = [r for r in full if r not in runs]
        print(f'  vs full-run list: {in_full}/{len(runs)} sample runs listed; {len(absent)} full runs absent from the sample')
        if len(fr):
            q = np.percentile(fr, [5, 50, 95])
            tot_full = sum(v[0] for v in full.values() if v[0])
            print(f'  per-run POT fraction: median {q[1]:.3f}, 5-95% [{q[0]:.3f}, {q[2]:.3f}], '
                  f'>0.5 in {(fr > 0.5).sum()} runs; total {pot_hdr:.4g} / {tot_full:.4g} = {pot_hdr / tot_full:.4f}')
    good_frac = None
    if good is not None and ismc == {True}:
        print('  good-run list not applied: MC passes data_quality_cut and borrows its run numbers from data')
    elif good is not None:
        g = [r for r in runs if r in good]
        ev_g = sum(runs[r]['events'] for r in g)
        pot_g = sum(runs[r]['pot'] for r in g)
        sp_g = sum(runs[r]['spills'] for r in g)
        frac = lambda a, b: a / b if b else float('nan')
        good_frac = frac(ev_g, n_ev)
        print(f'  good runs: {len(g)}/{len(runs)} sample runs are in the {len(good)}-run list; '
              f'{len(good) - len(g)} listed runs absent from the sample')
        print(f'    in good runs: events {ev_g} ({frac(ev_g, n_ev):.2%})'
              + (f', POT {pot_g:.6g} ({frac(pot_g, pot_hdr):.2%})' if pot_hdr else '')
              + (f', spills {sp_g:.6g} ({frac(sp_g, spills):.2%})' if spills else ''))
        bad_runs = sorted((r for r in runs if r not in good), key=lambda r: -runs[r]['events'])
        print(f'    largest runs outside the list (run:events): '
              + ', '.join(f'{r}:{runs[r]["events"]}' for r in bad_runs[:10]))
    return dict(name=name, files=len(files), events=n_ev, good_frac=good_frac, unique=len(ev_seen), dup=n_dup_ev,
                subruns=len(sub_file), multi=len(multi), dup_pot=dup_pot, pot_hdr=pot_hdr, pot_hist=pot_hist, spills=spills)


def samples_from_toml(path):
    """Enabled [[sample]] name/path pairs of a selection toml (no toml library needed)."""
    out, cur = [], None
    for line in open(path):
        s = line.split('#', 1)[0].strip()
        if s == '[[sample]]':
            if cur:
                out.append(cur)
            cur = {}
        elif cur is not None and '=' in s:
            k, v = (x.strip() for x in s.split('=', 1))
            if k in ('name', 'path', 'disable'):
                cur[k] = v.strip('"\'')
        elif s.startswith('[') and cur is not None:
            out.append(cur)
            cur = None
    if cur:
        out.append(cur)
    return [(c['name'], c['path']) for c in out if 'path' in c and c.get('disable', 'false') != 'true']


def read_full(path):
    full = {}
    with open(path) as fh:
        for row in csv.DictReader(fh):
            full[int(row['run'])] = (float(row['pot']), float(row['spills']) if row.get('spills') else None)
    return full


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    ap.add_argument('samples', nargs='*', help="name='glob' pairs")
    ap.add_argument('--samples-from', help='take the enabled [[sample]]s of a selection toml')
    ap.add_argument('--full-run-pot', help='CSV run,pot[,spills] of the full run set (external, e.g. beam files)')
    ap.add_argument('--full-for', default='onbeam', help='sample names (substring) to compare with --full-run-pot')
    ap.add_argument('--good-runs', help='selection/include/utilities.h: report the data exposure inside the '
                    'Run 2 good-run list (what data_quality_cut keeps)')
    ap.add_argument('--jobs', type=int, default=1,
                    help='parallel reader processes (pnfs opens are latency-bound; 8-16 is a good start)')
    ap.add_argument('--max-files', type=int, help='read only the first N files of each sample (quick look)')
    ap.add_argument('--out', default='pot_audit')
    a = ap.parse_args(argv)
    pairs = [tuple(s.split('=', 1)) for s in a.samples]
    if a.samples_from:
        pairs += samples_from_toml(a.samples_from)
    if not pairs:
        ap.error('no samples given')
    full = read_full(a.full_run_pot) if a.full_run_pot else None
    good = good_runs_from_header(a.good_runs) if a.good_runs else None
    rows = []
    for name, pat in pairs:
        files = glob.glob(pat)
        if a.max_files:
            files = sorted(files)[:a.max_files]
        r = audit(re.sub(r'\W', '_', name), files, a.out, full if full and a.full_for in name else None, good, a.jobs)
        if r:
            rows.append(r)
    print(f'\n{"sample":>16} {"files":>6} {"events":>10} {"dup ev":>7} {"subruns":>8} {"sub>1f":>7} '
          f'{"POT(hdr)":>11} {"POT(hist)":>11} {"spills":>10}')
    for r in rows:
        print(f'{r["name"]:>16} {r["files"]:6d} {r["events"]:10d} {r["dup"]:7d} {r["subruns"]:8d} {r["multi"]:7d} '
              f'{r["pot_hdr"]:11.4g} {r["pot_hist"]:11.4g} {r["spills"]:10.4g}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
