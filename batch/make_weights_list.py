#!/usr/bin/env python3
"""
Write the per-event weight file list for run_systematics from a selection toml.

run_systematics reads GENIE/flux universe weights from `[input].weights`, which
it hands to a ROOT TChain. A TChain wildcard can't express the osc production's
nested */*/*.root layout across two productions (run2 + run4), but run_systematics
also accepts a .txt file listing one input per line. This builds that list from
the SAME globs the selection used for its MC sample, so the weights always come
from exactly the files that were selected.

--exclude takes the input list batch/exclude_jobs.py wrote for the merge (every
input of the selection jobs left out of it), so the weights again come from
exactly the files whose events were kept. Each listed file must be one the globs
match.

Usage:
  make_weights_list.py SELECTION_TOML OUTPUT_TXT [--sample cv] [--exclude LIST]
"""
import argparse
import sys
from glob import glob

import toml

ap = argparse.ArgumentParser()
ap.add_argument("selection_toml")
ap.add_argument("output_txt")
ap.add_argument("--sample", default="cv", help="sample whose files carry the weights")
ap.add_argument("--exclude", help="file listing inputs to leave out (one per line)")
args = ap.parse_args()

samples = [s for s in toml.load(args.selection_toml).get("sample", []) if s.get("name") == args.sample]
if not samples:
    sys.exit(f"error: no [[sample]] named '{args.sample}' in {args.selection_toml}")
globs = []
for s in samples:
    globs += s["path"] if isinstance(s["path"], list) else [s["path"]]
files = sorted({f for g in globs for f in glob(g)})
if not files:
    sys.exit(f"error: sample '{args.sample}' globs matched no files: {globs}")
excluded = set()
if args.exclude:
    with open(args.exclude) as fh:
        excluded = {ln.strip() for ln in fh if ln.strip() and not ln.lstrip().startswith("#")}
    unknown = sorted(excluded.difference(files))
    if unknown:
        sys.exit(f"error: {len(unknown)} file(s) in {args.exclude} are not matched by the "
                 f"'{args.sample}' globs, e.g. {unknown[0]}")
    files = [f for f in files if f not in excluded]
with open(args.output_txt, "w") as fh:
    fh.write("\n".join(files) + "\n")
note = f", {len(excluded)} excluded via {args.exclude}" if excluded else ""
print(f"wrote {len(files)} weight files ({len(globs)} glob(s){note}) -> {args.output_txt}")
