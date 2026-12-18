#!/usr/bin/env python3
"""Integrated yields and uncertainty breakdown of a spineplot datamc config, from spineplot itself.

For one datamc config and its systematics ROOT, this builds a one-bin variable from the
config's `n_selected_flag` precompute (1 on every row), draws it with the config's own
samples, categories, exposure scaling and systematics, and prints:
  * the exposure-normalized yield of every category (the numbers in the figure legends,
    including entries outside any plotted range), the predicted total and the data;
  * the fractional uncertainty of the predicted total by source (the config's
    SpineFracUncertainty1D sources) and in total.
Nothing is written next to the config: the temporary config goes to a temp directory.

Usage (run from spineplot/):
  python3 ../batch/stage_yields.py CONFIG.toml SYS.root [--json out.json]
"""
import argparse
import json
import os
import re
import sys
import tempfile

import numpy as np
import toml

sys.path.insert(0, os.getcwd())
from analysis import Analysis  # noqa: E402  (spineplot, from the cwd)

VAR = 'n_selected_onebin'


def one_bin_config(cfg_path):
    """The config with its figures replaced by one spectrum and one fracunc of a one-bin variable."""
    cfg = toml.load(cfg_path)
    figs = cfg['figure']
    spec = next(a for f in figs for a in f['artists'] if a['type'] == 'SpineSpectra1D')
    frac = next(a for f in figs for a in f['artists']
                if a['type'] == 'SpineFracUncertainty1D' and not any(s.get('each') for s in a['sources']))
    style = next(f['style'] for f in figs if any(a is spec for a in f['artists']))
    cfg['variables'] = {VAR: {'key': 'n_selected_flag', 'range': [0.5, 1.5], 'nbins': 1, 'xlabel': 'all'}}
    cfg['figure'] = [
        {'name': 'yields', 'type': 'SimpleFigure', 'style': style,
         'artists': [{'type': 'SpineSpectra1D', 'variable': VAR,
                      'draw_kwargs': {'draw_error': spec.get('draw_kwargs', {}).get('draw_error', 'total'),
                                      'show_component_number': True}}]},
        {'name': 'fracunc', 'type': 'SimpleFigure', 'style': style,
         'artists': [{'type': 'SpineFracUncertainty1D', 'variable': VAR, 'sources': frac['sources']}]},
    ]
    cfg.pop('this_includes', None)
    return cfg


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('config')
    ap.add_argument('sys_root')
    ap.add_argument('--json')
    args = ap.parse_args()

    raw = toml.load(args.config)
    cfg = one_bin_config(args.config)
    for inc in raw.get('this_includes', []):            # resolve includes here, as Analysis would
        Analysis.handle_include(cfg, inc)
    cfg.setdefault('output', {})['path'] = tempfile.mkdtemp()
    with tempfile.NamedTemporaryFile('w', suffix='.toml', delete=False) as tf:
        toml.dump(cfg, tf)
    ana = Analysis(tf.name, args.sys_root)
    os.unlink(tf.name)

    ana.run_interactively('yields')
    art = next(a for a in ana._artists if a.__class__.__name__ == 'SpineSpectra1D')
    types = ana._category_types
    yields = {c: float(v) for c, v in art._onebincount.items()}
    pred = sum(v for c, v in yields.items() if types[c] == 'histogram')
    data = sum(v for c, v in yields.items() if types[c] == 'scatter')

    # run_interactively() weights the samples and their systematics; a second call would
    # apply the exposure weights again, so the second figure is drawn directly.
    ana._figures['fracunc'].create()
    fig = ana._figures['fracunc'].figure
    frac = {}
    for patch in fig.axes[0].patches:                   # SpineFracUncertainty1D draws ax.stairs
        lab = patch.get_label()
        if lab.startswith('_') or not hasattr(patch, 'get_data'):
            continue
        y = np.asarray(patch.get_data().values, dtype=float)
        frac[lab] = float(y[0]) if y.size == 1 else float('nan')

    order = ana._config['analysis']['category_labels']
    print(f'== {os.path.basename(args.config)}  ({args.sys_root})')
    for c in order:
        if c in yields:
            print(f'  {c:45s} {yields[c]:12.3f}')
    print(f'  {"PREDICTED TOTAL":45s} {pred:12.3f}')
    print(f'  {"DATA":45s} {data:12.0f}   data/pred {data / pred if pred else float("nan"):.3f}')
    for k, v in frac.items():
        print(f'  frac unc {k:36s} {v:8.4f}  (±{v * pred:.2f} events)')
    if args.json:
        with open(args.json, 'w') as f:
            json.dump({'config': args.config, 'yields': yields, 'pred': pred, 'data': data, 'frac': frac}, f, indent=1)


if __name__ == '__main__':
    main()
