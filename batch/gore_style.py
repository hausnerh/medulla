"""The spineplot gOre look (technote Fig 1) for the stand-alone batch/ plotting scripts.

One source of truth: the style sheet, title, figure size and orange mark are read from
spineplot/configurations/common/styles.toml, and the marks are drawn by spineplot's own
`mark_preliminary` / `mark_pot`, so a change there reaches every gOre plot.

    import gore_style as GS
    with GS.use():                                   # muon2024.mplstyle
        fig, ax = GS.figure('selected_icarus_cc_Xg1p')
        ...draw...
        GS.decorate(fig, ax, 'selected_icarus_cc_Xg1p', pot=1.97e19)
        fig.savefig(path)

Simulation-only plots pass `simulation=True`, which reads "ICARUS Simulation Analysis In-Progress".
"""
import contextlib
import importlib.util
import os

import matplotlib.pyplot as plt
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
SPINE = os.path.join(ROOT, 'spineplot')
STYLES_TOML = os.path.join(SPINE, 'configurations', 'common', 'styles.toml')

SIGNAL = 'selected_icarus_1g1p'
CC_SIDEBAND = 'selected_icarus_cc_Xg1p'
NONFID_SIDEBAND = 'selected_icarus_nonfid_NgNp'


def _load_spine_utilities():
    """spineplot/utilities.py alone (numpy + matplotlib), without importing the spineplot package."""
    spec = importlib.util.spec_from_file_location('spineplot_utilities', os.path.join(SPINE, 'utilities.py'))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


_SU = _load_spine_utilities()


def _load_toml(path):
    try:
        import tomllib
    except ModuleNotFoundError:                     # python < 3.11
        import tomli as tomllib
    with open(path, 'rb') as f:
        return tomllib.load(f)


def styles():
    """All [[style]] tables of styles.toml, keyed by name."""
    return {s['name']: s for s in _load_toml(STYLES_TOML)['style']}


def get(name=SIGNAL):
    s = styles()
    if name not in s:
        raise KeyError(f'no style {name!r} in {STYLES_TOML}; have {sorted(s)}')
    return s[name]


def label(name=SIGNAL, simulation=False):
    """The orange mark text; the simulation variant inserts 'Simulation' after the bold experiment name."""
    text = get(name)['mark_preliminary']
    if simulation:
        head, sep, tail = text.partition('$ ')
        assert sep and 'Simulation' not in text, text
        text = f'{head}$ Simulation {tail}'
    return text


def sheet(name=SIGNAL):
    """Path of the style's .mplstyle sheet (muon2024), for plt.style.use."""
    return os.path.join(SPINE, get(name)['style_sheet'])


@contextlib.contextmanager
def use(name=SIGNAL):
    """Apply the style's .mplstyle sheet for the duration of the block."""
    with plt.style.context(sheet(name)):
        yield


def figure(name=SIGNAL, figsize=None, **subplots_kw):
    """plt.subplots at the style's default figure size; call inside `use()`."""
    return plt.subplots(figsize=figsize or get(name)['default_figsize'], **subplots_kw)


def decorate(fig, ax, name=SIGNAL, pot=None, simulation=False, title=True, vadj=0, hadj=0):
    """Bold-ICARUS figure title, orange mark top left, POT top right; as spineplot's SpectraPlot1D.

    Call after the axis limits are final: both marks are placed in data coordinates.
    `title` may be True (the style's title), False/None (none) or a string (a different region name).
    Log axes are handled (marks in axes coordinates); vadj/hadj shift the marks as in spineplot.
    """
    st = get(name)
    if title:
        fig.suptitle(st['title'] if title is True else title)
    text = label(name, simulation)
    show_pot = pot is not None and st.get('mark_pot', True)
    if ax.get_xscale() == 'linear' and ax.get_yscale() == 'linear':
        _SU.mark_preliminary(ax, text, vadj=vadj, hadj=hadj)
        if show_pot:
            _SU.mark_pot(ax, pot, horizontal=True, vadj=vadj)
        return
    # spineplot places the marks in data coordinates as fractions of a linear axis range, which lands
    # mid-axis on a log scale. Same fractions, color and sizes, in axes coordinates instead.
    y = 1.01 + vadj
    ax.text(0.025 + hadj, y, text, transform=ax.transAxes, fontsize=14, color='#d67a11')
    if show_pot:
        mag = int(np.floor(np.log10(pot)))
        ax.text(0.98, y, f'{pot / 10**mag:.2f}' + f'$\\times 10^{{{mag}}}$ POT', transform=ax.transAxes,
                fontsize=13, color='black', horizontalalignment='right')


# Layers, bottom to top: stacked MC histogram, MC uncertainty band, data points.
Z_STACK, Z_BAND, Z_DATA = 1, 2, 3


def mc_band(ax, edges, total, err, label='MC stat.'):
    """spineplot's MC uncertainty band: gray, alpha 0.5, '///' hatch, floored at 0; above the stack, below data.

    `total` and `err` are the per-bin MC sum and its uncertainty (len(edges) - 1 values). Returns the bar
    container, which carries the legend entry.
    """
    edges, total, err = (np.asarray(v, dtype=float) for v in (edges, total, err))
    lo = np.maximum(total - err, 0.0)
    return ax.bar(0.5 * (edges[1:] + edges[:-1]), total + err - lo, width=np.diff(edges), bottom=lo,
                  color='gray', alpha=0.5, hatch='///', edgecolor='dimgray', linewidth=0,
                  label=label, zorder=Z_BAND)


def data_points(ax, edges, counts, label='Data', **kw):
    """Data as black points with sqrt(N) error bars, on the top layer."""
    edges, counts = np.asarray(edges, dtype=float), np.asarray(counts, dtype=float)
    kw = {'fmt': 'o', 'color': 'k', 'zorder': Z_DATA, **kw}
    return ax.errorbar(0.5 * (edges[1:] + edges[:-1]), counts, yerr=np.sqrt(counts), label=label, **kw)
