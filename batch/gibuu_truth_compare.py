#!/usr/bin/env python3
"""GiBUU vs GENIE at truth level: the gOre truth categories per POT, read straight from flat CAFs.

No SPINE is needed: only the CAF truth (rec.mc.nu) and TotalPOT are read, so the
GiBUU production flat CAFs (which have no rec.dlp) can be compared with the GENIE
central value as they are.

The categories are the gOre signal config's (selection/toml/gOre_1g1p_signal_osc_run2.toml),
with the same thresholds and first-match order, applied to every true neutrino:
  0 NC Δ→Nγ (1γ1p)   1 NC Δ→Nγ (other p)   2 Other NC 1γ   3 NC π0 (Δ)   4 NC π0 (other)
  5 NC π±   6 Other NC   7 CC νe   8 Other CC
"Δ" depends on the generator:
  GENIE  resnum == 0                (Δ(1232), as medulla's is_resonance(0))
  GiBUU  genie_mode == 2            (GiBUU production ID; resnum is not filled by GiBUU)
GiBUU events carry a generator weight (rec.mc.nu.genweight) that every rate must use;
as in the GiBUU-for-analyzers recipe, NaN or <= 0 is replaced by 1 (and counted).
GENIE neutrinos get weight 1.

Rates are given in the ICARUS active volume (AV) and in medulla's fiducial volume
(FV, the reco fiducial_cut applied to the true vertex, dangling cable included), so
that a difference in the generation volume of the two productions does not enter.

True vertex: rec.mc.nu.position. Both the GENIE (icarus_run2_cvmc) and the GiBUU flat
CAFs leave rec.mc.nu.vtx NaN for every neutrino and fill position (checked on one file
of each, 2026-12-09), so the script reads position and stops on any NaN vertex.

Double processing: an event is identified by its (run, subrun, event) key AND its truth
content (number of neutrinos, summed energy and vertex). The key alone is not unique in
overlay MC: the GENIE cv sample has 400 keys shared by two files each (8 file pairs)
whose neutrinos differ, i.e. distinct simulated events on the same overlaid data
event. Those are kept and counted in the summary. A repeated key with identical truth
content is the same event twice, which would inflate the POT and the statistics, so the
script stops. Either way <out>/<sample>_repeated_keys.txt lists the keys and files.
Use --keys-only to run just this check, which reads only the small branches.

Usage (gpvm, any python with uproot + awkward + matplotlib). The GiBUU list must be the
SAM definition's files, not a directory glob: a production directory can hold undeclared
copies of a job's output.
  DEF=production_mc_GIBUU_BNB_overlays_sample_v10_06_00_13_flatcaf
  samweb list-definition-files $DEF | sort > gibuu_def.names
  find /pnfs/sbn/data/sbn_fd/poms_production/mc/GIBUU_BNB/overlays/v10_06_00_06p07/flatcaf -name '*.root' \\
      | awk -F/ 'NR==FNR{d[$0];next} ($NF in d)' gibuu_def.names - > gibuu_flatcaf.list
  wc -l gibuu_def.names gibuu_flatcaf.list          # the two counts must be equal
  python3 batch/gibuu_truth_compare.py \\
      --genie '/pnfs/sbn/persistent/users/mueller/osc/icarus/flatcaf/icarus_run2_cvmc/*/*/*.root' \\
      --gibuu @gibuu_flatcaf.list --jobs 8 --out gibuu_truth
Paths may be files, globs, or @file lists (one path per line). --max-files N reads the
first N files of each sample (sorted) for a quick look.
"""
import argparse
import glob
import math
import multiprocessing
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

# Masses in MeV, as medulla's selection/include/*variables.h.
ELECTRON_MASS, MUON_MASS, PION_MASS, PROTON_MASS = 0.5109989461, 105.6583745, 139.57039, 938.2720813
# Thresholds in MeV, as the [parameters] of the gOre signal config.
GAMMA_THR, MUON_THR, PION_THR, PROTON_THR, ELECTRON_THR = 25.0, 25.0, 25.0, 50.0, 25.0

CATEGORIES = ['NC Δ→Nγ (1γ1p)', 'NC Δ→Nγ (other p)', 'Other NC 1γ', 'NC π0 (Δ)', 'NC π0 (other)',
              'NC π±', 'Other NC', 'CC νe', 'Other CC']
GENERATORS = ('genie', 'gibuu')

KEYS = ['rec.hdr.run', 'rec.hdr.subrun', 'rec.hdr.evt']
NU = ['rec.mc.nu.iscc', 'rec.mc.nu.pdg', 'rec.mc.nu.E', 'rec.mc.nu.genie_mode', 'rec.mc.nu.resnum',
      'rec.mc.nu.position.x', 'rec.mc.nu.position.y', 'rec.mc.nu.position.z']
PRIM = ['rec.mc.nu.prim..length', 'rec.mc.nu.prim.pdg', 'rec.mc.nu.prim.genE', 'rec.mc.nu.prim.start_process']
GENWEIGHT = 'rec.mc.nu.genweight'
VTX = ['rec.mc.nu.position.x', 'rec.mc.nu.position.y', 'rec.mc.nu.position.z']
FINGERPRINT = ['rec.mc.nu.E'] + VTX


def expand(specs):
    """Files from paths, globs and @lists; sorted, with repeats kept so they can be caught."""
    out = []
    for s in specs:
        if s.startswith('@'):
            with open(s[1:]) as f:
                out += [ln.strip() for ln in f if ln.strip() and not ln.startswith('#')]
        else:
            out += sorted(glob.glob(s)) or [s]
    return out


def in_av(x, y, z):
    """ICARUS active volume, the bounds of medulla's containment cut (cuts.h)."""
    ax = np.abs(x)
    return (ax > 61.12) & (ax < 359.45) & (y > -181.71) & (y < 130.59) & (z > -894.95) & (z < 894.95)


def in_fv(x, y, z):
    """medulla's ICARUS fiducial_cut (cuts.h) on the true vertex, with avoid_icarus_dangling_cable."""
    ax = np.abs(x)
    fv = ((ax > 61.12 + 10.0) & (ax < 359.45 - 10.0) & (y > -181.71 + 10.0) & (y < 130.59 - 10.0)
          & (z > -894.95 + 10.0) & (z < 894.95 - 50.0))
    cable = (x > 210.215) & (y > 60) & (z > 290) & (z < 390)
    return fv & ~cable


def categorize(iscc, is_delta, n_gamma, n_p, n_pipm, n_pi0, n_e, n_mu):
    """First-match category index, as medulla walks the [[category]] list."""
    nc = ~iscc
    one_gamma = (n_gamma == 1) & (n_pipm == 0) & (n_pi0 == 0) & (n_e == 0) & (n_mu == 0)
    rules = [
        nc & is_delta & one_gamma & (n_p == 1),
        nc & is_delta & one_gamma,
        nc & ~is_delta & one_gamma,
        nc & is_delta & (n_pi0 > 0),
        nc & (n_pi0 > 0),
        nc & (n_pipm > 0),
        nc,
        iscc & (n_e > 0),
        iscc,
    ]
    return np.select(rules, list(range(len(rules))), default=-1)


def check_vertex(a, path):
    """Stop on a NaN true vertex: it would silently drop the neutrino from the AV and FV."""
    import awkward as ak
    for b in VTX:
        n = int(np.sum(~np.isfinite(ak.to_numpy(ak.flatten(a[b])).astype(float))))
        if n:
            raise RuntimeError(f'{path}: {n} neutrinos with a NaN true vertex in {b}')


def fingerprint(a):
    """Per-event truth content: number of neutrinos, then summed E and vertex x, y, z."""
    import awkward as ak
    cols = [ak.to_numpy(ak.num(a['rec.mc.nu.E'], axis=1)).astype(float)]
    cols += [ak.to_numpy(ak.sum(a[b], axis=1)).astype(float) for b in FINGERPRINT]
    return np.stack(cols, axis=1)


def read_keys(path, generator):
    """Only the event keys, the truth fingerprint and the POT of one flat CAF (--keys-only)."""
    import uproot
    with uproot.open(path) as f:
        t = f['recTree']
        missing = [b for b in KEYS + FINGERPRINT if b not in t.keys()]
        if missing:
            raise RuntimeError(f'{path}: missing branches {missing}')
        a = t.arrays(KEYS + FINGERPRINT, library='ak')
        pot = float(np.sum(f['TotalPOT'].values()))
    check_vertex(a, path)
    keys = np.stack([np.asarray(a[k]).astype(np.int64) for k in KEYS], axis=1)
    return None, keys, pot, fingerprint(a)


def read_file(path, generator):
    """Per-neutrino truth columns, the event keys and the POT of one flat CAF."""
    import awkward as ak
    import uproot
    with uproot.open(path) as f:
        t = f['recTree']
        need = KEYS + NU + PRIM + ([GENWEIGHT] if generator == 'gibuu' else [])
        missing = [b for b in need if b not in t.keys()]
        if missing:
            raise RuntimeError(f'{path}: missing branches {missing}')
        a = t.arrays(need, library='ak')
        pot = float(np.sum(f['TotalPOT'].values()))
    check_vertex(a, path)
    flat = lambda b: ak.to_numpy(ak.flatten(a[b]))            # noqa: E731  one row per neutrino
    plen = ak.flatten(a['rec.mc.nu.prim..length'])
    nprim = len(ak.flatten(a['rec.mc.nu.prim.pdg']))
    if int(ak.sum(plen)) != nprim:
        raise RuntimeError(f'{path}: prim..length sums to {int(ak.sum(plen))}, {nprim} primaries stored')
    prim = lambda b: ak.unflatten(ak.flatten(a[b]), plen)     # noqa: E731  primaries per neutrino
    pdg, e, sp = prim('rec.mc.nu.prim.pdg'), 1000.0 * prim('rec.mc.nu.prim.genE'), prim('rec.mc.nu.prim.start_process')
    apdg = abs(pdg)
    count = lambda m: ak.to_numpy(ak.sum(m, axis=1))           # noqa: E731
    lead = lambda v: ak.to_numpy(ak.fill_none(ak.max(v, axis=1), np.nan))  # noqa: E731
    gamma = (pdg == 22) & (e >= GAMMA_THR)
    proton = (pdg == 2212) & (e - PROTON_MASS >= PROTON_THR)
    cols = dict(
        iscc=flat('rec.mc.nu.iscc').astype(bool),
        pdg=flat('rec.mc.nu.pdg'), E=flat('rec.mc.nu.E'), mode=flat('rec.mc.nu.genie_mode'),
        resnum=flat('rec.mc.nu.resnum'),
        x=flat(VTX[0]), y=flat(VTX[1]), z=flat(VTX[2]),
        n_gamma=count(gamma), n_p=count(proton),
        n_pipm=count((apdg == 211) & (e - PION_MASS >= PION_THR)),
        n_pi0=count((pdg == 111) & (sp == 0)),
        n_e=count((apdg == 11) & (e - ELECTRON_MASS >= ELECTRON_THR)),
        n_mu=count((apdg == 13) & (e - MUON_MASS >= MUON_THR)),
        gamma_E=lead(e[gamma]), proton_KE=lead((e - PROTON_MASS)[proton]),
    )
    cols['w_raw'] = flat(GENWEIGHT).astype(float) if generator == 'gibuu' else np.ones(len(cols['E']))
    keys = np.stack([ak.to_numpy(a[k]).astype(np.int64) for k in KEYS], axis=1)
    return cols, keys, pot, fingerprint(a)


def _read_one(args):
    return read_file(*args)


def _read_keys_one(args):
    return read_keys(*args)


def repeat_report(files, parts, generator, out):
    """Classify repeated event keys and write the files involved.

    Returns (summary text, keys with identical truth content, extra rows that are distinct events)."""
    keys = np.concatenate([p[1] for p in parts])
    fp = np.concatenate([p[3] for p in parts])
    fidx = np.repeat(np.arange(len(parts)), [len(p[1]) for p in parts])
    _, inv, cnt = np.unique(keys, axis=0, return_inverse=True, return_counts=True)
    inv = inv.ravel()
    rows = np.flatnonzero(cnt[inv] > 1)
    rows = rows[np.lexsort((fidx[rows], inv[rows]))]
    groups = np.split(rows, np.flatnonzero(np.diff(inv[rows])) + 1) if len(rows) else []
    same = [bool(np.allclose(fp[g], fp[g[0]], rtol=1e-6, atol=1e-6, equal_nan=True)) for g in groups]
    by_files = {}
    for g, s in zip(groups, same):
        k = tuple(sorted({int(i) for i in fidx[g]}))
        n, ns = by_files.get(k, (0, 0))
        by_files[k] = (n + 1, ns + s)
    n_same = sum(same)
    n_diff = len(groups) - n_same
    extra = len(rows) - len(groups)
    extra_diff = sum(len(g) - 1 for g, sm in zip(groups, same) if not sm)
    text = (f'{generator}: {extra} repeated (run, subrun, event) keys in {len(files)} files '
            f'({len(groups)} keys seen more than once, in {len(by_files)} sets of files).\n'
            f'  identical truth content (double processing): {n_same} keys\n'
            f'  different truth content (distinct events sharing a key): {n_diff} keys\n')
    lines = [text, 'File sets, most repeated keys first (keys, of which identical content):']
    for k, (n, ns) in sorted(by_files.items(), key=lambda kv: -kv[1][0]):
        lines.append(f'  {n} keys, {ns} identical:')
        lines += [f'    {files[i]}' for i in k]
    lines.append('')
    lines.append('First 50 repeated keys: run subrun event | file | n_nu sumE sum_x sum_y sum_z')
    for g in groups[:50]:
        for i in g:
            lines.append(f'  {keys[i][0]} {keys[i][1]} {keys[i][2]} | {files[fidx[i]]} | '
                         + ' '.join(f'{v:.6g}' for v in fp[i]))
    if out:
        path = os.path.join(out, f'{generator}_repeated_keys.txt')
        with open(path, 'w') as f:
            f.write('\n'.join(lines) + '\n')
        text += f'  details: {path}\n'
    return text, n_same, extra_diff


class _Serial:
    """In-process stand-in for the pool (--jobs 1)."""
    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def map(self, fn, items, chunksize=1):
        return map(fn, items)


def load(files, generator, jobs, out=None, keys_only=False):
    """Concatenate every file of a sample; stop on repeated event keys (report written to out)."""
    if not files:
        raise SystemExit(f'{generator}: no files')
    if len(set(files)) != len(files):
        raise SystemExit(f'{generator}: {len(files) - len(set(files))} files are listed more than once')
    parts = []
    work = [(f, generator) for f in files]
    reader = _read_keys_one if keys_only else _read_one
    # spawn, not the Linux default fork: a --jobs 8 run hung at 26500/35544 GENIE files (every worker
    # idle, the parent waiting for a result, no CPU used). The cause was not established; a forked
    # worker can inherit a lock held by one of the parent's threads, which spawn rules out.
    spawn = multiprocessing.get_context('spawn')
    with ProcessPoolExecutor(max_workers=jobs, mp_context=spawn) if jobs > 1 else _Serial() as ex:
        for i, part in enumerate(ex.map(reader, work, chunksize=8)):
            parts.append(part)
            if (i + 1) % 500 == 0 or i + 1 == len(files):
                print(f'  {generator}: {i + 1}/{len(files)} files', flush=True)
    keys = np.concatenate([p[1] for p in parts])
    pot = sum(p[2] for p in parts)
    uniq = np.unique(keys, axis=0)
    shared = 0
    if len(uniq) != len(keys):
        text, n_same, shared = repeat_report(files, parts, generator, out)
        if n_same:
            raise SystemExit(text + '  Stopping: events would be counted twice. Resolve this before any rates.')
        print(text + '  Kept: every repeated key holds different events, so no event is counted twice.', flush=True)
    if keys_only:
        return None, dict(files=len(files), events=len(keys), pot=pot, shared_keys=shared)
    cols = {k: np.concatenate([p[0][k] for p in parts]) for k in parts[0][0]}
    w = cols['w_raw']
    bad = ~np.isfinite(w) | (w <= 0)
    cols['w'] = np.where(bad, 1.0, w)
    is_delta = cols['resnum'] == 0 if generator == 'genie' else cols['mode'] == 2
    cols['cat'] = categorize(cols['iscc'], is_delta, cols['n_gamma'], cols['n_p'], cols['n_pipm'],
                             cols['n_pi0'], cols['n_e'], cols['n_mu'])
    cols['av'] = in_av(cols['x'], cols['y'], cols['z'])
    cols['fv'] = in_fv(cols['x'], cols['y'], cols['z'])
    info = dict(files=len(files), events=len(keys), neutrinos=len(w), pot=pot, guarded=int(bad.sum()),
                shared_keys=shared,
                w_mean=float(np.mean(cols['w'])) if len(w) else math.nan)
    return cols, info


def rates(cols, pot, volume):
    """Per category: raw count, weighted rate per 1e20 POT and its MC-stat error."""
    scale = 1e20 / pot
    sel = cols[volume]
    out = []
    for c in range(len(CATEGORIES)):
        m = sel & (cols['cat'] == c)
        w = cols['w'][m]
        out.append((int(m.sum()), scale * w.sum(), scale * math.sqrt(np.sum(w * w))))
    return out


def summary(samples, out):
    lines = []
    for g, (cols, info) in samples.items():
        lines.append(f"{g:6s} files {info['files']}  events {info['events']}  neutrinos {info['neutrinos']}  "
                     f"POT {info['pot']:.4e}  mean weight {info['w_mean']:.4f}  weights set to 1 (NaN/<=0): {info['guarded']}  "
                     f"distinct events on a shared key: {info['shared_keys']}")
    rows = []
    for vol in ('av', 'fv'):
        r = {g: rates(cols, info['pot'], vol) for g, (cols, info) in samples.items()}
        lines.append(f'\n{vol.upper()}: events per 1e20 POT (raw MC count)')
        lines.append(f"  {'category':22s} {'GENIE':>22s} {'GiBUU':>22s} {'GiBUU/GENIE':>16s}")
        for c, name in enumerate(CATEGORIES):
            (n0, v0, e0), (n1, v1, e1) = r['genie'][c], r['gibuu'][c]
            ratio = v1 / v0 if v0 > 0 else math.nan
            rerr = ratio * math.hypot(e0 / v0, e1 / v1) if v0 > 0 and v1 > 0 else math.nan
            lines.append(f'  {name:22s} {v0:10.3f}±{e0:<7.3f}({n0:6d}) {v1:10.3f}±{e1:<7.3f}({n1:6d}) '
                         f'{ratio:8.3f}±{rerr:.3f}')
            rows.append([vol, c, name, n0, v0, e0, n1, v1, e1, ratio, rerr])
    # Which GiBUU processes make the NC 1γ categories (FV, weighted): GENIE has no non-resonant pion background.
    cols, info = samples['gibuu']
    lines.append('\nGiBUU process (genie_mode) of the NC 1γ categories in the FV, events per 1e20 POT:')
    for c in (0, 1, 2):
        m = cols['fv'] & (cols['cat'] == c)
        modes, inv = np.unique(cols['mode'][m], return_inverse=True)
        wsum = np.bincount(inv, weights=cols['w'][m]) * 1e20 / info['pot'] if m.any() else []
        lines.append(f'  {CATEGORIES[c]}: ' + ', '.join(f'{int(md)}: {ws:.3f}' for md, ws in zip(modes, wsum)))
    text = '\n'.join(lines)
    print(text)
    with open(os.path.join(out, 'truth_summary.txt'), 'w') as f:
        f.write(text + '\n')
    with open(os.path.join(out, 'truth_rates.csv'), 'w') as f:
        f.write('volume,category,name,genie_n,genie_rate,genie_err,gibuu_n,gibuu_rate,gibuu_err,ratio,ratio_err\n')
        for row in rows:
            f.write(','.join(str(v) for v in row) + '\n')


PLOTS = [  # (file stem, column, mask over FV neutrinos, bin edges, x label)
    ('nc_delta_gamma_Enu', 'E', lambda c: np.isin(c['cat'], (0, 1)), np.linspace(0, 3, 31), r'True $E_\nu$ [GeV]'),
    ('nc_delta_gamma_Egamma', 'gamma_E', lambda c: np.isin(c['cat'], (0, 1)), np.linspace(0, 600, 25),
     r'True photon energy [MeV]'),
    ('nc_delta_gamma_1p_protonKE', 'proton_KE', lambda c: c['cat'] == 0, np.linspace(0, 600, 25),
     r'True proton kinetic energy [MeV]'),
    ('other_nc_gamma_Enu', 'E', lambda c: c['cat'] == 2, np.linspace(0, 3, 31), r'True $E_\nu$ [GeV]'),
]


def plots(samples, out):
    import gore_style as GS
    names = {'genie': 'GENIE (CV)', 'gibuu': 'GiBUU'}
    with GS.use():
        for stem, col, mask, edges, xlabel in PLOTS:
            fig, ax = GS.figure()
            for g, (cols, info) in samples.items():
                m = cols['fv'] & mask(cols)
                w = cols['w'][m] * 1e20 / info['pot']
                h, _ = np.histogram(cols[col][m], bins=edges, weights=w)
                e2, _ = np.histogram(cols[col][m], bins=edges, weights=w * w)
                line = ax.stairs(h, edges, label=f'{names[g]} ({h.sum():.2f})', linewidth=2)
                ax.stairs(h + np.sqrt(e2), edges, baseline=np.maximum(h - np.sqrt(e2), 0), fill=True,
                          alpha=0.25, color=line.get_edgecolor())
            ax.set_xlabel(xlabel)
            ax.set_ylabel(r'True neutrinos in FV / $10^{20}$ POT')
            ax.set_xlim(edges[0], edges[-1])
            ax.set_ylim(bottom=0, top=ax.get_ylim()[1] * 1.3)
            ax.legend(loc='upper right')
            GS.decorate(fig, ax, title=False, simulation=True)
            for ext in ('png', 'pdf'):
                fig.savefig(os.path.join(out, f'{stem}.{ext}'))
            import matplotlib.pyplot as plt
            plt.close(fig)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--genie', nargs='+', required=True, help='GENIE flat CAFs (files, globs, @lists)')
    ap.add_argument('--gibuu', nargs='+', required=True, help='GiBUU flat CAFs (files, globs, @lists)')
    ap.add_argument('--max-files', type=int, default=0, help='read only the first N files of each sample')
    ap.add_argument('--genie-stride', type=int, default=1,
                    help='read every Nth GENIE file (spread over all directories; POT is summed over the files read)')
    ap.add_argument('--gibuu-stride', type=int, default=1, help='read every Nth GiBUU file')
    ap.add_argument('--jobs', type=int, default=4)
    ap.add_argument('--out', default='gibuu_truth')
    ap.add_argument('--no-plots', action='store_true')
    ap.add_argument('--keys-only', action='store_true',
                    help='only check every sample for repeated event keys (reads the small branches)')
    args = ap.parse_args(argv)
    os.makedirs(args.out, exist_ok=True)
    samples = {}
    for g in GENERATORS:
        files = expand(getattr(args, g))[::getattr(args, f'{g}_stride')]
        if args.max_files:
            files = files[:args.max_files]
        print(f'{g}: reading {len(files)} files', flush=True)
        samples[g] = load(files, g, args.jobs, args.out, args.keys_only)
        if args.keys_only:
            i = samples[g][1]
            print(f'{g}: {i["files"]} files, {i["events"]} events, POT {i["pot"]:.4e}, no event twice '
                  f'({i["shared_keys"]} distinct events on a shared key)', flush=True)
    if args.keys_only:
        return 0
    summary(samples, args.out)
    if not args.no_plots:
        plots(samples, args.out)
    print(f'outputs in {args.out}/')
    return 0


if __name__ == '__main__':
    sys.exit(main())
