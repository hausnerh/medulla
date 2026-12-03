#!/usr/bin/env python3
"""
S/sqrt(S+B) re-optimization of the gOre 1γ1p stage2 (pi0_rejection) and
stage3 (egamma_separation) thresholds, from a merged signal sys output.

The stage2/3 cuts are emulated on the stage1 (preselection) tree, mirroring
selection/include/gOre/cuts_gOre.h (strict inequalities, NaN fails, no
subleading shower); the emulation is checked against the stage2/3 tree
counts before anything is optimized.

S = true_category 0 (NC Δ→Nγ 1γ1p). B = every other MC category plus the
off-beam cosmics. Weights match spineplot: MC scaled by POT and off-beam by
livetime to the onbeam exposure. The argmax does not depend on the exposure.

Methods
  seq   the analysisTools procedure (run_analysis_gOre.cc): one cut at a time
        in the original order and ranges, 1000 steps, each on top of the
        previous ones, starting from preselection + no subleading shower.
  iter  coordinate ascent: each cut re-optimized with all the others at their
        current values (N-1), swept until nothing moves.
  2d    (γ primary softmax, Δ-mass halfwidth) grid with the other five cuts at
        their current values; FOM 3x3-smoothed before the argmax.
On a 1D FOM plateau the plateau midpoint is taken rather than its edge.

Every method is validated by random split-halves: optimize on one half, then
evaluate on the other, relative to the current cuts on the same half. With
O(100) stage1 signal MC events this is what separates real gain from
overtraining.

With --ncdr the dedicated NC Δ radiative sample (batch/ncdeltarad) is mixed
into the CV's NC RES rows category by category (see combine()): ~18x the CV
signal statistics, ~1.2x for the NC π0 background, unbiased at every cut.

Usage
  python batch/gore_cut_opt.py output_gOre_1g1p_sys.root --out cutopt
  python batch/gore_cut_opt.py ... --fom purity   # sqrt(purity)*S/sqrt(S+B)
  python batch/gore_cut_opt.py ... --ncdr gOre_1g1p_signal_ncdeltarad_run2.root \\
      --ncdr-weights <persistent_base>/gen_sidecar/ncdeltarad_weights.csv

The dirt (out-of-FV) MC is required background: --dirt <medulla output of the
dirt sample> (batch/sample_subset_toml.py --keep dirt), or --no-dirt-ok.
"""
import argparse
import json
import os
import sys

import numpy as np
import pandas as pd
import uproot

CATS = ['NC Δ→Nγ (1γ1p)', 'NC Δ→Nγ (other topo)', 'Other NC 1γXp post-FSI',
        'NC π0 (Δ res)', 'NC π0 (other)', 'NC π±', 'Other NC', 'CC νe',
        'Other CC', 'Cosmic', 'Dirt']
DIRT = CATS.index('Dirt')       # every row of the dirt MC (--dirt) is background

# (name, branch, kind, current threshold, analysisTools scan range);
# kind 'lo' passes x > t, 'hi' passes x < t. Order = analysisTools order.
CUTS = [
    ('gamma_primary_softmax',  'reco_leading_primary_gOre_primary_softmax',    'lo', 0.999100, (0.99, 1.0)),
    ('proton_primary_softmax', 'reco_leading_primary_proton_primary_softmax',  'lo', 0.951300, (0.9, 1.0)),
    ('delta_mass_halfwidth',   'dm_dev',                                       'hi', 59.7,     (0.0, 300.0)),
    ('start_dedx',             'reco_leading_primary_gOre_start_dedx',         'lo', 4.07,     (0.0, 5.0)),
    ('axial_spread',           'reco_leading_primary_gOre_axial_spread',       'lo', -0.5,     (-0.5, 1.0)),
    ('directional_spread',     'reco_leading_primary_gOre_directional_spread', 'hi', 0.037,    (0.0, 1.0)),
    ('photon_softmax',         'reco_leading_primary_gOre_photon_softmax',     'lo', 0.9225,   (0.9, 1.0)),
]
NAMES = [c[0] for c in CUTS]
STAGE2 = NAMES[:3]
NOMINAL = {c[0]: c[3] for c in CUTS}
OPEN = {c[0]: (-1e9 if c[2] == 'lo' else 1e9) for c in CUTS}
NSTEP = 1000
G2D = np.round(np.arange(0.9960, 0.99981, 0.0001), 5)
H2D = np.arange(30.0, 201.0, 5.0)


def hist_sum(f, key):
    return float(f[key].values().sum())


WANT = {c[1] for c in CUTS if c[1] != 'dm_dev'} | {
    'reco_delta_mass_P', 'reco_subleading_primary_gOre_shower_ke', 'true_category',
    'true_cc', 'true_interaction_mode'}


def derived(df):
    df['dm_dev'] = (df['reco_delta_mass_P'] - 1232.0).abs()
    df['no_sub'] = ~(df['reco_subleading_primary_gOre_shower_ke'] > 0)


def load(path):
    f = uproot.open(path)
    pot_on = hist_sum(f, 'events/onbeam/POT')
    lt_on = hist_sum(f, 'events/onbeam/Livetime')
    want = WANT
    out = {}
    for s, scale in (('full', pot_on / hist_sum(f, 'events/full/POT')),
                     ('offbeam', lt_on / hist_sum(f, 'events/offbeam/Livetime')),
                     ('onbeam', 1.0)):
        t = f[f'events/{s}/selected_1g1p_stage1']
        df = t.arrays([b for b in want if b in t.keys()], library='pd')
        if s != 'full':
            df['true_category'] = 9 if s == 'offbeam' else -1
        df['true_category'] = df['true_category'].fillna(9).astype(int)
        derived(df)
        df['w'] = scale
        out[s] = df
    return f, out, pot_on


def load_ncdr(path, key='ncdeltarad'):
    """stage1 rows of sample `key` in a medulla output (the ncdeltarad sample, or
    the dirt MC), its POT and its stage2/3 tree sizes (for the emulation check)."""
    f = uproot.open(path)
    if 'events' not in f or key not in f['events']:
        raise SystemExit(f'{path} has no events/{key} (keys: {list(f.keys())}): medulla still running, '
                         f'or it failed? Check its log for "medulla rc=".')
    d = f[f'events/{key}']
    t = d['selected_1g1p_stage1']
    have = set(t.keys())
    want = WANT | {'Run', 'Subrun', 'Evt', 'true_baryon_res_code'}
    miss = sorted(b for b in want if b not in have)
    if miss:
        raise SystemExit(f'{path}: {key}/selected_1g1p_stage1 lacks {miss}')
    df = t.arrays(sorted(want), library='pd')
    derived(df)
    n23 = tuple(d[f'selected_1g1p_stage{k}'].num_entries for k in (2, 3))
    return df, float(np.sum(d['POT'].values())), n23


def combine(cv, nd, side, pot_cv, pot_nd, pot_on, alpha=None):
    """Mix the CV's NC RES rows with the ncdeltarad rows, category by category.

    CV NC RES rows in category c get weight x alpha_c; the ncdeltarad neutrino
    rows get sidecar weight x POT_on / POT_ncdr x (1 - alpha_c). Both samples
    estimate the same nominal NC RES rows, so any alpha fixed before the scan
    keeps every yield unbiased; alpha_c = 1 / (1 + gain_c) (gain_c = the
    sample's effective statistics relative to the CV, as in sample_check.py)
    roughly minimises the variance. ncdeltarad rows without a neutrino match
    are dropped: the CV and off-beam samples already carry those.
    `alpha` (per category) overrides the computed one, e.g. to reuse the
    stage1 alpha on the stage2/3 trees. Returns (cv, nd, per-category table)."""
    import sample_check as SC
    cols = {k: nd[k].to_numpy(dtype=float) for k in SC.BRANCHES}
    w_side, _, _ = SC.join(cols, side)
    nu = SC.neutrino(cols)
    nd = nd[nu].copy()
    w_side = w_side[nu]
    cat = nd['true_category'].to_numpy().astype(int)
    fixed = alpha is not None
    alpha, table = (np.asarray(alpha, float).copy() if fixed else np.ones(len(CATS))), []
    for c in range(len(CATS)):
        m = cat == c
        gain = pot_nd * w_side[m].sum() / (w_side[m] ** 2).sum() / pot_cv if m.any() else 0.0
        if not fixed:
            alpha[c] = 1.0 / (1.0 + gain)
        table.append({'category': CATS[c], 'ncdr_rows': int(m.sum()), 'gain': gain, 'alpha': alpha[c],
                      'combined_stats_vs_cv': 1.0 + gain})
    cv = cv.copy()
    res = ((cv['true_cc'] == 0) & (cv['true_interaction_mode'] == 1)).to_numpy()
    ccat = cv['true_category'].to_numpy().astype(int)
    cv['w'] = cv['w'].to_numpy() * np.where(res, alpha[ccat], 1.0)
    nd['true_category'] = cat
    nd['w'] = w_side * (pot_on / pot_nd) * (1.0 - alpha[cat])
    return cv, nd, pd.DataFrame(table)


def passes(df, thr, names=NAMES):
    m = df['no_sub'].to_numpy().copy()
    for name, br, kind, *_ in CUTS:
        if name not in names:
            continue
        x = df[br].to_numpy()
        with np.errstate(invalid='ignore'):
            m &= (x > thr[name]) if kind == 'lo' else (x < thr[name])
    return m


class Optimizer:
    def __init__(self, ev, sig, fom_kind, bkg_syst=0.0):
        self.ev, self.sig, self.kind, self.bkg_syst = ev, sig, fom_kind, bkg_syst

    def fom(self, s, b, b2=0.0):
        s, b = np.asarray(s, float), np.asarray(b, float)
        if self.kind == 'sigma_x':
            # 1 / sigma(x) for the signal scale factor x at x = 1: N = x S + B,
            # sigma_x^2 = (S + B + (f_B B)^2 + b2) / S^2 with a fractional
            # background normalisation uncertainty f_B and the MC statistical
            # variance of the background prediction b2 = sum(w^2).
            v = s + b + (self.bkg_syst * b) ** 2 + np.asarray(b2, float)
            return np.where(v > 0, s / np.sqrt(np.maximum(v, 1e-300)), 0.0)
        f = np.where(s + b > 0, s / np.sqrt(np.maximum(s + b, 1e-300)), 0.0)
        if self.kind == 'purity':
            f = f * np.sqrt(np.where(s + b > 0, s / np.maximum(s + b, 1e-300), 0.0))
        return f

    def b2_floor(self, w):
        """One average background MC event's weight, squared: with no background
        MC left after the cuts the background is unknown, not zero."""
        m = ~self.sig & (w > 0)
        return float(np.mean(w[m])) ** 2 if m.any() else 0.0

    def summary(self, w, thr):
        m = passes(self.ev, thr)
        S, B = float((w * self.sig)[m].sum()), float((w * ~self.sig)[m].sum())
        # MC statistical errors on the expected yields: sqrt(sum of w^2).
        S_err = float(np.sqrt(((w * self.sig)[m] ** 2).sum()))
        B_err = float(np.sqrt(((w * ~self.sig)[m] ** 2).sum()))
        # Expected sensitivity to the signal scale factor x (counting, one bin):
        # sigma_x at x = 1, and the expected significance excluding x = 3.18
        # (MiniBooNE-excess scaling, MicroBooNE's benchmark) if x = 1, with the
        # variance taken under the x = 3.18 hypothesis.
        f_b = self.bkg_syst
        v_b = (f_b * B) ** 2 + B_err ** 2 + self.b2_floor(w)
        sigma_x = float(np.sqrt(S + B + v_b) / S) if S > 0 else float('inf')
        z318 = float(2.18 * S / np.sqrt(3.18 * S + B + v_b)) if S > 0 else 0.0
        return dict(S=S, S_err=S_err, B=B, B_err=B_err, sigma_x=sigma_x, z_x3p18=z318,
                    fom=float(self.fom(S, B, B_err ** 2 + self.b2_floor(w))), eff=S / float((w * self.sig).sum()),
                    purity=S / (S + B) if S + B else 0.0,
                    nS=int((self.sig & m & (w > 0)).sum()), nB=int((~self.sig & m & (w > 0)).sum()))

    def scan(self, w, thr, name, active):
        base = passes(self.ev, thr, [n for n in active if n != name])
        _, br, kind, _, (lo, hi) = next(c for c in CUTS if c[0] == name)
        x = self.ev[br].to_numpy()
        grid = lo + (hi - lo) * np.arange(NSTEP) / NSTEP
        with np.errstate(invalid='ignore'):
            P = (x[None, :] > grid[:, None]) if kind == 'lo' else (x[None, :] < grid[:, None])
        P &= base[None, :]
        S = P @ (w * self.sig)
        B = P @ (w * ~self.sig)
        return grid, S, B, self.fom(S, B, P @ (w ** 2 * ~self.sig) + self.b2_floor(w))

    @staticmethod
    def best(grid, F):
        i = j = int(np.argmax(F))
        while j + 1 < len(F) and np.isclose(F[j + 1], F[i], rtol=1e-12, atol=0):
            j += 1
        return 0.5 * (grid[i] + grid[j])

    def seq(self, w):
        thr, active = dict(OPEN), []
        for name in NAMES:
            active.append(name)
            thr[name] = self.best(*self.scan(w, thr, name, active)[::3])
        return thr

    def iter(self, w, start=NOMINAL, maxit=20):
        thr = dict(start)
        for _ in range(maxit):
            moved = False
            for name in NAMES:
                t = self.best(*self.scan(w, thr, name, NAMES)[::3])
                if not np.isclose(t, thr[name]):
                    thr[name], moved = t, True
            if not moved:
                break
        return thr

    def grid2d(self, w):
        others = [n for n in NAMES if n not in ('gamma_primary_softmax', 'delta_mass_halfwidth')]
        base = passes(self.ev, NOMINAL, others)
        gps = self.ev['reco_leading_primary_gOre_primary_softmax'].to_numpy()
        dmd = self.ev['dm_dev'].to_numpy()
        with np.errstate(invalid='ignore'):
            P = base[None, None, :] & (gps[None, None, :] > G2D[:, None, None]) & (dmd[None, None, :] < H2D[None, :, None])
        S, B = P @ (w * self.sig), P @ (w * ~self.sig)
        return S, B, self.fom(S, B, P @ (w ** 2 * ~self.sig) + self.b2_floor(w))

    def two_d(self, w):
        F = self.grid2d(w)[2]
        Pd = np.pad(F, 1, mode='edge')
        Fs = sum(Pd[1 + a:1 + a + F.shape[0], 1 + b:1 + b + F.shape[1]] for a in (-1, 0, 1) for b in (-1, 0, 1)) / 9
        i, j = np.unravel_index(np.argmax(Fs), Fs.shape)
        thr = dict(NOMINAL)
        thr['gamma_primary_softmax'], thr['delta_mass_halfwidth'] = float(G2D[i]), float(H2D[j])
        return thr


def composition(ev, w, thr):
    m = passes(ev, thr)
    out = []
    for c in range(len(CATS)):
        mc = m & (ev['true_category'] == c).to_numpy()
        if mc.any():
            out.append(f'{CATS[c]} {w[mc].sum():.3f} ({int(mc.sum())})')
    return '; '.join(out)


SCAN_LABELS = {
    'gamma_primary_softmax': r'$\gamma$ primary softmax (lower bound)',
    'proton_primary_softmax': r'$p$ primary softmax (lower bound)',
    'delta_mass_halfwidth': r'$|m_\Delta - 1232|$ half-width [MeV]',
    'start_dedx': r'shower start d$E$/d$x$ [MeV/cm] (lower bound)',
    'axial_spread': 'axial spread (lower bound)',
    'directional_spread': 'directional spread (upper bound)',
    'photon_softmax': 'photon softmax (lower bound)',
}


def draw_scan(ax, opt, w, thr, name, sets, lw=1.5):
    g, S, B, F = opt.scan(w, thr, name, NAMES)
    ax.plot(g, S / S.max() if S.max() else S, label='Signal (rel. to max)', color='#eb6834', lw=lw, ls='--')
    ax.plot(g, B / B.max() if B.max() else B, label='Background (rel. to max)', color='#2a78d6', lw=lw, ls='-.')
    ax.plot(g, np.where(S + B > 0, S / np.maximum(S + B, 1e-300), np.nan), label='Purity', color='#1baf7a',
            lw=lw, ls=':')
    ax.plot(g, F / F.max() if F.max() else F, label='FOM (rel. to max)', color='black', lw=lw + 0.5)
    ax.axvline(NOMINAL[name], color='gray', ls='--', lw=1, label='original threshold')
    ax.axvline(sets['two_d'][name], color='#e34948', ls=':', lw=1.5, label='2D re-tune')
    ax.set_ylim(0, 1.05)


def plots(opt, w, sets, out, pot=None):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    for setname in ('nominal', 'two_d'):
        thr = sets[setname]
        fig, axs = plt.subplots(2, 4, figsize=(20, 9))
        for ax, name in zip(axs.flat, NAMES):
            draw_scan(ax, opt, w, thr, name, sets)
            ax.set_title(name)
        axs.flat[-1].axis('off')
        axs.flat[0].legend(fontsize=8)
        fig.suptitle(f'N-1 scans, other cuts at the {setname} thresholds')
        fig.tight_layout()
        fig.savefig(f'{out}/nm1_scans_{setname}.png', dpi=90)
        plt.close(fig)
    # One figure per cut about the re-tuned set, for the technote (gOre style, simulation only).
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import gore_style as GS
    with GS.use():
        for name in NAMES:
            fig, ax = GS.figure()
            draw_scan(ax, opt, w, sets['two_d'], name, sets, lw=2)
            ax.set_xlabel(SCAN_LABELS.get(name, name))
            ax.set_ylabel('Relative to maximum')
            ax.legend(loc='best')
            GS.decorate(fig, ax, simulation=True, pot=pot)
            fig.savefig(f'{out}/nm1_scan_two_d_{name}.pdf')
            fig.savefig(f'{out}/nm1_scan_two_d_{name}.png', dpi=150)
            plt.close(fig)
    S, B, F = opt.grid2d(w)
    fig, ax = plt.subplots(figsize=(8, 6))
    im = ax.pcolormesh(H2D, G2D, F, shading='nearest')
    fig.colorbar(im, label=f'FOM at {pot:.3g} POT' if pot else 'FOM at the onbeam exposure')
    ax.plot(NOMINAL['delta_mass_halfwidth'], NOMINAL['gamma_primary_softmax'], 'wx', ms=10, label='current')
    ax.plot(sets['two_d']['delta_mass_halfwidth'], sets['two_d']['gamma_primary_softmax'], 'r*', ms=14, label='2D re-tune')
    ax.set_xlabel('|M_Δ − 1232| halfwidth [MeV]')
    ax.set_ylabel('γ primary softmax lower bound')
    ax.legend()
    fig.tight_layout()
    fig.savefig(f'{out}/fom2d_softmax_dmass.png', dpi=90)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('sysroot', help='merged signal output (events/{full,offbeam,onbeam}/selected_1g1p_stage*)')
    ap.add_argument('--out', default='cutopt')
    ap.add_argument('--fom', choices=['ssb', 'purity', 'sigma_x'], default='ssb',
                    help="ssb: S/sqrt(S+B); purity: sqrt(purity)*S/sqrt(S+B) (last analysisTools get_fom); "
                         "sigma_x: 1/sigma(x) for the signal scale factor, S/sqrt(S+B+(f_B*B)^2+MC stat var of B) "
                         "(depends on the exposure: set --pot to the analysis POT)")
    ap.add_argument('--bkg-syst', type=float, default=0.2,
                    help='f_B, fractional background normalisation uncertainty for --fom sigma_x (default 0.2)')
    ap.add_argument('--nsplit', type=int, default=20, help='random split-halves for validation')
    ap.add_argument('--ncdr', help='medulla output of the ncdeltarad sample: mixed into the CV NC RES rows')
    ap.add_argument('--ncdr-weights', help='gen_sidecar/ncdeltarad_weights.csv (required with --ncdr)')
    ap.add_argument('--ncdr-key', default='ncdeltarad')
    ap.add_argument('--dirt', help='medulla output with the dirt MC (sample_subset_toml.py --keep dirt)')
    ap.add_argument('--dirt-key', default='dirt')
    ap.add_argument('--no-dirt-ok', action='store_true', help='run without the dirt background')
    ap.add_argument('--pot', type=float,
                    help='quote yields (and FOM values) at this POT instead of the onbeam exposure; '
                         'the ssb/purity optima do not change, the sigma_x optimum does')
    a = ap.parse_args()
    if a.ncdr and not a.ncdr_weights:
        ap.error('--ncdr needs --ncdr-weights')
    os.makedirs(a.out, exist_ok=True)
    pd.set_option('display.width', 250)
    pd.set_option('display.max_columns', 30)

    f, d, pot_on = load(a.sysroot)
    print(f'onbeam exposure {pot_on:.4g} POT')
    for s, df in d.items():
        n2, n3 = (f[f'events/{s}/selected_1g1p_stage{k}'].num_entries for k in (2, 3))
        e2, e3 = int(passes(df, NOMINAL, STAGE2).sum()), int(passes(df, NOMINAL).sum())
        ok = (e2, e3) == (n2, n3)
        print(f'  emulation {s:8s}: stage1 {len(df)}, stage2 {e2}/{n2}, stage3 {e3}/{n3}  {"OK" if ok else "MISMATCH"}')
        if not ok:
            raise SystemExit('cut emulation does not reproduce the stage trees -- update CUTS to the selection toml')

    mc = d['full']
    if a.ncdr:
        import sys
        sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ncdeltarad'))
        import sample_check as SC
        if not {'true_cc', 'true_interaction_mode'} <= set(mc.columns):
            raise SystemExit('the CV stage1 tree lacks true_cc / true_interaction_mode: cannot find its NC RES rows')
        nd, pot_nd, (n2, n3) = load_ncdr(a.ncdr, a.ncdr_key)
        e2, e3 = int(passes(nd, NOMINAL, STAGE2).sum()), int(passes(nd, NOMINAL).sum())
        ok = (e2, e3) == (n2, n3)
        print(f'  emulation ncdr    : stage1 {len(nd)}, stage2 {e2}/{n2}, stage3 {e3}/{n3}  {"OK" if ok else "MISMATCH"}')
        if not ok:
            raise SystemExit('cut emulation does not reproduce the ncdeltarad stage trees')
        pot_cv = hist_sum(f, 'events/full/POT')
        mc, nd, tab_mix = combine(mc, nd, SC.read_weights(a.ncdr_weights), pot_cv, pot_nd, pot_on)
        print(f'\nCV + ncdeltarad, per category (POT cv {pot_cv:.4g}, ncdr {pot_nd:.4g}); CV NC RES rows x alpha, '
              f'ncdr rows x (1 - alpha):')
        print(tab_mix[tab_mix['ncdr_rows'] > 0].to_string(index=False, float_format=lambda v: f'{v:.3f}'))
        mc = pd.concat([mc, nd], ignore_index=True)
    if a.dirt:
        dr, pot_dr, (n2, n3) = load_ncdr(a.dirt, a.dirt_key)
        e2, e3 = int(passes(dr, NOMINAL, STAGE2).sum()), int(passes(dr, NOMINAL).sum())
        ok = (e2, e3) == (n2, n3)
        print(f'  emulation dirt    : stage1 {len(dr)}, stage2 {e2}/{n2}, stage3 {e3}/{n3}  {"OK" if ok else "MISMATCH"}')
        if not ok:
            raise SystemExit('cut emulation does not reproduce the dirt stage trees')
        # Out-of-FV interactions are background whatever their truth topology:
        # one category. Rows without a neutrino match (overlay cosmics) are
        # dropped, as run_systematics drops them from the CV (events/full):
        # the off-beam sample is the only cosmic source.
        c = dr['true_category'].to_numpy(dtype=float)
        dr = dr[np.isfinite(c) & (c != 9)].copy()
        dr['true_category'] = DIRT
        dr['w'] = pot_on / pot_dr
        print(f'  dirt: {len(dr)} stage1 rows, POT {pot_dr:.4g}')
        mc = pd.concat([mc, dr], ignore_index=True)
    elif not a.no_dirt_ok:
        raise SystemExit('no --dirt: the background lacks the out-of-FV (dirt) MC. '
                         'Pass --dirt <medulla output>, or --no-dirt-ok to run without it.')
    ev = pd.concat([mc, d['offbeam']], ignore_index=True)
    sig = (ev['true_category'] == 0).to_numpy()
    pot_q = a.pot or pot_on
    w = ev['w'].to_numpy() * (pot_q / pot_on)       # the thresholds do not depend on this scale
    opt = Optimizer(ev, sig, a.fom, a.bkg_syst)
    if a.fom == 'sigma_x':
        print(f'FOM sigma_x: f_B = {a.bkg_syst}, at {pot_q:.3g} POT (the optimum depends on both)')

    sets = {'nominal': dict(NOMINAL), 'seq': opt.seq(w), 'iter': opt.iter(w), 'two_d': opt.two_d(w)}
    tab = pd.DataFrame([{'set': k, **t, **opt.summary(w, t)} for k, t in sets.items()])
    print(f'\nthresholds and expected yields at {pot_q:.3g} POT (FOM = {a.fom}); '
          f'S/B ± MC stat error; nS/nB = raw MC rows behind them:')
    print(tab.to_string(index=False, float_format=lambda v: f'{v:.5g}'))
    print('\ncomposition, weighted (raw MC):')
    for k, t in sets.items():
        print(f'  {k:8s}: {composition(ev, w, t)}')

    rng = np.random.default_rng(7)
    gains = {k: [] for k in ('seq', 'iter', 'two_d')}
    for _ in range(a.nsplit):
        tr = rng.random(len(ev)) < 0.5
        wt, we = np.where(tr, 2 * w, 0.0), np.where(~tr, 2 * w, 0.0)
        nom = opt.summary(we, NOMINAL)['fom']
        for k, fn in (('seq', opt.seq), ('iter', opt.iter), ('two_d', opt.two_d)):
            gains[k].append(opt.summary(we, fn(wt))['fom'] / nom if nom else np.nan)
    print(f'\nsplit-half validation ({a.nsplit} random halves): held-out FOM / current cuts on the same half')
    for k, g in gains.items():
        q = np.nanpercentile(g, [16, 50, 84])
        print(f'  {k:6s} median {q[1]:.3f}  [16%, 84%] = [{q[0]:.3f}, {q[2]:.3f}]  worse than current in {np.mean(np.array(g) < 1):.0%}')

    tab.to_csv(f'{a.out}/thresholds.csv', index=False)
    json.dump({'fom': a.fom, 'sets': sets, 'split_gain': gains}, open(f'{a.out}/thresholds.json', 'w'), indent=1)
    try:
        import matplotlib  # noqa: F401
    except ImportError:
        print(f'\nwrote {a.out}/thresholds.csv, thresholds.json (no matplotlib: plots skipped)')
        return
    plots(opt, w, sets, a.out, pot_q)
    print(f'\nwrote {a.out}/thresholds.csv, thresholds.json, nm1_scans_*.png, fom2d_softmax_dmass.png')


if __name__ == '__main__':
    main()
