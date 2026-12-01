#!/usr/bin/env python3
"""
Expected sensitivity of the gOre 1γ1p selection to a scale factor x on
BR(Δ→Nγ), as a single-bin (Δ-mass window) counting experiment.

PRELIMINARY: one bin, one background-normalisation nuisance. It stands in for
the binned fit with the full systematic covariance until that exists.

x scales the Nγ entry of GENIE's Δ decay table. GENIE renormalises the Δ
branching ratios at the invariant mass W of every decay (see
batch/ncdeltarad/delta_br.py), so raising BR(Nγ) also LOWERS every
non-radiative Δ decay. Near the Δ pole, with b = BR(Nγ) = 0.006:
    radiative decays       s(x) = x / (1 - b + b x)
    non-radiative decays   r(x) = 1 / (1 - b + b x)
Everything that is not a Δ decay is unchanged. The expected count is
    ν(x, θ) = s(x) (S + R) + (1 + θ) [r(x) D + O]
S the 1γ1p signal, R the radiative Δ decays in the background categories
(other topology), D the Δ→Nπ background, O the rest (non-Δ NC, CC, cosmics,
dirt). θ is the background normalisation, Gaussian with width
sqrt(f_B^2 + f_MC^2): f_B an assumed fractional systematic and f_MC = B_err/B
the MC statistical one (fixed by the MC, not the exposure).
--static-bkg drops the unitarity factors (s = x, r = 1): the assumption of the
cut-optimisation FOM.

The test statistic for x on the Asimov data set of x_true, with θ profiled:
    q(x) = 2 [ν - n + n ln(n / ν)] + θ̂² / σ_θ²
sqrt(q(3.18)) for x_true = 1 is the expected exclusion of the MiniBooNE-excess
scaling; sqrt(q(1)) for x_true = 3.18 the expected rejection of the nominal
rate if the excess scaling were true.

Inputs: the yields of one threshold set from gore_cut_opt.py's thresholds.csv
(S, B, B_err at the --pot that run used) and the composition of B.

Usage
  python batch/gore_sensitivity.py cutopt_sx0.2/thresholds.csv --set two_d \\
      --pot-ref 5.595e20 --out sensitivity
"""
import argparse
import csv
import os

import numpy as np
from scipy.optimize import minimize_scalar

BR_GAMMA = 0.006                    # GENIE nominal BR(Δ→Nγ) (delta_br.NOMINAL)
X_LEE = 3.18                        # MiniBooNE-excess scaling
EXPOSURES = (('10% run 2', 1.974e19), ('run 2', 1.974e20), ('run 2 + run 4', 5.55e20))
# Validated categorical slots 1-4 (dataviz reference palette, light mode); each
# curve also gets its own line style since slots 3-4 are below 3:1 contrast.
COLORS = ('#2a78d6', '#eb6834', '#1baf7a', '#eda100')
STYLES = ('-', '--', '-.', ':')


def s_scale(x, b=BR_GAMMA):
    return x / (1.0 - b + b * x)


def r_scale(x, b=BR_GAMMA):
    return 1.0 / (1.0 - b + b * x)


class Model:
    def __init__(self, S, B, f_mc, frac_dpi=0.87, frac_rad=0.006, f_b=0.2, static=False):
        self.S, self.f_b, self.f_mc, self.static = S, f_b, f_mc, static
        self.R, self.D = frac_rad * B, frac_dpi * B
        self.O = B - self.R - self.D

    def scaled(self, k):
        m = Model.__new__(Model)
        m.__dict__.update(self.__dict__)
        m.S, m.R, m.D, m.O = k * self.S, k * self.R, k * self.D, k * self.O
        return m

    @property
    def sigma_theta(self):
        return np.hypot(self.f_b, self.f_mc)

    def nu(self, x, theta=0.0):
        s, r = (x, 1.0) if self.static else (s_scale(x), r_scale(x))
        return s * (self.S + self.R) + (1.0 + theta) * (r * self.D + self.O)

    def q(self, x, x_true=1.0):
        n = self.nu(x_true)
        st = self.sigma_theta

        def nll(t):
            v = self.nu(x, t)
            return 2.0 * (v - n + n * np.log(n / v)) + (t / st) ** 2 if v > 0 else np.inf
        if st == 0:
            return nll(0.0)
        return minimize_scalar(nll, bounds=(-0.99, 5.0 * st + 1.0), method='bounded',
                               options={'xatol': 1e-9}).fun

    def sigma_x(self):
        """Half-width of the q <= 1 interval about x = 1 (Asimov, x_true = 1)."""
        xs = np.linspace(0.0, 4.0, 4001)
        qs = np.array([self.q(x) for x in xs])
        inside = xs[qs <= 1.0]
        return 0.5 * (inside.max() - inside.min())


def latex_pot(pot):
    e = int(np.floor(np.log10(pot)))
    return rf'${pot / 10 ** e:.2g}\times10^{{{e}}}$'


def read_set(path, name):
    with open(path) as f:
        for row in csv.DictReader(f):
            if row['set'] == name:
                return {k: (float(v) if k != 'set' else v) for k, v in row.items()}
    raise SystemExit(f'{path}: no set {name!r}')


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('thresholds', help='gore_cut_opt.py thresholds.csv')
    ap.add_argument('--set', default='two_d')
    ap.add_argument('--pot-ref', type=float, required=True, help='the POT the csv yields are quoted at')
    ap.add_argument('--frac-dpi', type=float, default=0.87, help='fraction of B from Δ→Nπ decays')
    ap.add_argument('--frac-rad', type=float, default=0.006, help='fraction of B from radiative Δ decays '
                                                                  '(other topologies)')
    ap.add_argument('--fb', type=float, nargs='+', default=[0.0, 0.1, 0.2, 0.3])
    ap.add_argument('--fb-main', type=float, default=0.2)
    ap.add_argument('--out', default='sensitivity')
    a = ap.parse_args(argv)

    r = read_set(a.thresholds, a.set)
    k1 = 1.0 / a.pot_ref                                  # yields per POT
    base = Model(r['S'] * k1, r['B'] * k1, r['B_err'] / r['B'], a.frac_dpi, a.frac_rad, a.fb_main)
    os.makedirs(a.out, exist_ok=True)
    print(f'set {a.set}: S = {r["S"]:.3g}, B = {r["B"]:.3g} (f_MC = {base.f_mc:.3f}) at {a.pot_ref:.4g} POT; '
          f'B = {a.frac_dpi:.0%} Δ→Nπ, {a.frac_rad:.1%} radiative Δ, rest static')
    print(f'unitarity at x = {X_LEE}: signal x{s_scale(X_LEE):.4f}, Δ→Nπ background x{r_scale(X_LEE):.4f}')

    print(f'\n{"exposure":>16} {"POT":>9} {"S":>7} {"B":>7} {"sigma_x":>8} {"Z(excl 3.18)":>13} '
          f'{"static bkg":>11} {"Z(rej 1|3.18)":>14}   (f_B = {a.fb_main})')
    for label, pot in EXPOSURES:
        m = base.scaled(pot)
        ms = Model(m.S, m.R + m.D + m.O, m.f_mc, a.frac_dpi, a.frac_rad, a.fb_main, static=True)
        print(f'{label:>16} {pot:9.3g} {m.S:7.3f} {m.R + m.D + m.O:7.3f} {m.sigma_x():8.3f} '
              f'{np.sqrt(m.q(X_LEE)):13.2f} {np.sqrt(ms.q(X_LEE)):11.2f} {np.sqrt(m.q(1.0, X_LEE)):14.2f}')

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size': 13, 'axes.spines.top': False, 'axes.spines.right': False})
    tag = 'Counting experiment, single $m_\\Delta$ window (preliminary)'

    # q(x) at the three exposures
    fig, ax = plt.subplots(figsize=(7, 5))
    xs = np.linspace(0.0, 4.5, 451)
    for (label, pot), c, ls in zip(EXPOSURES, COLORS, STYLES):
        m = base.scaled(pot)
        ax.plot(xs, [m.q(x) for x in xs], color=c, ls=ls, lw=2, label=f'{label} ({latex_pot(pot)} POT)')
    for lvl, txt in ((1, r'1$\sigma$'), (4, r'2$\sigma$'), (9, r'3$\sigma$')):
        ax.axhline(lvl, color='0.6', lw=1)
        ax.text(4.45, lvl + 0.2, txt, ha='right', va='bottom', color='0.35', fontsize=11)
    ax.axvline(X_LEE, color='0.35', lw=1, ls=':')
    ax.text(X_LEE + 0.05, 0.3, f'x = {X_LEE}', color='0.35', fontsize=11)
    ax.set_xlim(0, 4.5)
    ax.set_ylim(0, 16)
    ax.set_xlabel(r'$x = \mathcal{B}(\Delta\to N\gamma)\,/\,\mathcal{B}_\mathrm{GENIE}(\Delta\to N\gamma)$')
    ax.set_ylabel(r'$q(x)$ (Asimov, $x_\mathrm{true} = 1$)')
    ax.set_title(f'{tag}\n$f_B = {a.fb_main}$', fontsize=11, loc='left')
    ax.legend(frameon=False, loc='upper left')
    fig.tight_layout()
    fig.savefig(f'{a.out}/q_vs_x.pdf')
    fig.savefig(f'{a.out}/q_vs_x.png', dpi=150)
    plt.close(fig)

    # Z(exclude x = 3.18 | x = 1) vs POT for several f_B
    pots = np.logspace(np.log10(5e18), np.log10(1.5e21), 60)
    fig, ax = plt.subplots(figsize=(7, 5))
    for fb, c, ls in zip(a.fb, COLORS, STYLES):
        z = [np.sqrt(Model(base.S, base.R + base.D + base.O, base.f_mc, a.frac_dpi, a.frac_rad, fb)
                     .scaled(p).q(X_LEE)) for p in pots]
        ax.plot(pots, z, color=c, ls=ls, lw=2, label=f'$f_B = {fb:g}$')
    for label, pot in EXPOSURES:
        ax.axvline(pot, color='0.75', lw=1)
        ax.text(pot * 1.06, 0.98, label, rotation=90, va='top', color='0.35', fontsize=10,
                transform=ax.get_xaxis_transform())
    for lvl in (3, 5):
        ax.axhline(lvl, color='0.6', lw=1)
    ax.set_xscale('log')
    ax.set_ylim(0, None)
    ax.set_xlabel('Exposure [POT]')
    ax.set_ylabel(rf'Expected exclusion of $x = {X_LEE}$ [$\sigma$]')
    ax.set_title(f'{tag}\n$x_\\mathrm{{true}} = 1$; $f_\\mathrm{{MC}} = {base.f_mc:.2f}$ in every curve',
                 fontsize=11, loc='left')
    ax.legend(frameon=False, loc='center left', bbox_to_anchor=(0.0, 0.62))
    fig.tight_layout()
    fig.savefig(f'{a.out}/z_vs_pot.pdf')
    fig.savefig(f'{a.out}/z_vs_pot.png', dpi=150)
    plt.close(fig)
    print(f'\nwrote {a.out}/q_vs_x.{{pdf,png}} and {a.out}/z_vs_pot.{{pdf,png}}')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
