"""Tests for batch/gore_style.py against the real spineplot styles.toml."""
import os
import sys

import pytest

mpl = pytest.importorskip('matplotlib')
mpl.use('Agg')
sys.path.insert(0, os.path.dirname(__file__))
import gore_style as GS  # noqa: E402


def test_gore_styles_carry_the_analysis_label():
    for name in (GS.SIGNAL, GS.CC_SIDEBAND, GS.NONFID_SIDEBAND):
        assert GS.label(name) == r'$\bf{ICARUS}$ Analysis In-Progress'
    assert GS.label(simulation=True) == r'$\bf{ICARUS}$ Simulation Analysis In-Progress'


def test_decorate_draws_title_orange_mark_and_pot():
    with GS.use():
        fig, ax = GS.figure()
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 10)
        GS.decorate(fig, ax, pot=1.97358e19)
        assert mpl.rcParams['axes.titlesize'] == 36                   # muon2024 sheet is active
    texts = {t.get_text(): t for t in ax.texts}
    mark = texts[GS.label()]
    assert mark.get_color() == '#d67a11' and mark.get_fontsize() == 14
    assert r'1.97$\times 10^{19}$ POT' in texts
    assert fig._suptitle.get_text() == GS.get()['title']
    assert list(fig.get_size_inches()) == [9.0, 6.0]
    assert mpl.rcParams['axes.titlesize'] != 36                       # and undone after the block


def test_mc_band_is_hatched_floored_and_layered_under_the_data():
    import numpy as np
    with GS.use():
        fig, ax = GS.figure()
        stack = ax.hist([0.5, 1.5], bins=[0, 1, 2], weights=[3.0, 1.0], zorder=GS.Z_STACK)[2]
        band = GS.mc_band(ax, [0, 1, 2], [3.0, 1.0], [1.0, 2.0])
        data = GS.data_points(ax, [0, 1, 2], [4, 0])
    lo = [p.get_y() for p in band.patches]
    hi = [p.get_y() + p.get_height() for p in band.patches]
    assert np.allclose(lo, [2.0, 0.0]) and np.allclose(hi, [4.0, 3.0])     # 1 - 2 floored at 0
    assert all(p.get_hatch() == '///' and p.get_zorder() == GS.Z_BAND for p in band.patches)
    assert max(p.get_zorder() for p in stack) < GS.Z_BAND < data.lines[0].get_zorder()
    assert band.get_label() == 'MC stat.'


def test_log_axis_marks_stay_at_the_top_corners():
    with GS.use():
        fig, ax = GS.figure()
        ax.set_xscale('log')
        ax.set_xlim(5e18, 1.5e21)
        ax.set_ylim(0, 7)
        GS.decorate(fig, ax, pot=1.97358e19, simulation=True)
    mark, pot = ax.texts
    assert mark.get_transform() is ax.transAxes and mark.get_position() == (0.025, 1.01)
    assert mark.get_color() == '#d67a11' and 'Simulation Analysis' in mark.get_text()
    assert pot.get_text() == r'1.97$\times 10^{19}$ POT' and pot.get_position()[0] == 0.98
