#!/usr/bin/env python3
"""
Find the selection jobs that read given input files, so they can be left out of
the merge and their inputs out of the weight list.

A selection job reads a batch of input files and writes one output whose events
and POT cannot be split back into its files (the selected-event trees carry only
run/subrun/evt). An input that has to be dropped after the selection ran (e.g. a
flat CAF that became unreadable) is therefore removed by removing its whole job:
the job's output from the merge (its events and its POT), and every input of
that job from the weight list, so the weights keep coming from exactly the
files that were selected.

Every listed file must be an input of exactly one job; anything else is an
error, so a typo or a stale list cannot silently exclude nothing (or twice).

Usage:
  exclude_jobs.py PROJECT_DB EXCLUDE_LIST OUT_JOBIDS OUT_INPUTS
EXCLUDE_LIST: one input path per line (blank lines and '#' comments ignored).
OUT_JOBIDS:   the excluded job ids, one per line.
OUT_INPUTS:   every input file of the excluded jobs, one per line, sorted.
"""
import sqlite3
import sys

import toml


def main(argv):
    if len(argv) != 5:
        sys.exit(__doc__)
    db, exclude_list, out_jobids, out_inputs = argv[1:]
    with open(exclude_list) as fh:
        wanted = {ln.strip() for ln in fh if ln.strip() and not ln.lstrip().startswith('#')}
    if not wanted:
        sys.exit(f'error: {exclude_list} lists no files')

    conn = sqlite3.connect(db)
    rows = conn.execute('SELECT c.jobid, j.sample, c.cfg FROM configuration c '
                        'JOIN jobs j ON j.jobid = c.jobid ORDER BY c.jobid').fetchall()
    conn.close()

    found = {f: [] for f in wanted}
    jobs = {}
    for jobid, sample, cfg in rows:
        paths = []
        for s in toml.loads(cfg).get('sample', []):
            paths += s['path'] if isinstance(s['path'], list) else [s['path']]
        hit = wanted.intersection(paths)
        for f in hit:
            found[f].append(jobid)
        if hit:
            jobs[jobid] = (sample, sorted(paths))

    missing = sorted(f for f, j in found.items() if not j)
    multiple = sorted(f'{f} (jobs {j})' for f, j in found.items() if len(j) > 1)
    if missing or multiple:
        msg = [f'error: every listed file must be an input of exactly one job in {db}']
        msg += [f'  in no job: {f}' for f in missing]
        msg += [f'  in several jobs: {f}' for f in multiple]
        sys.exit('\n'.join(msg))

    inputs = sorted({p for _, paths in jobs.values() for p in paths})
    with open(out_jobids, 'w') as fh:
        fh.write(''.join(f'{j}\n' for j in sorted(jobs)))
    with open(out_inputs, 'w') as fh:
        fh.write(''.join(f'{p}\n' for p in inputs))
    for jobid, (sample, paths) in sorted(jobs.items()):
        bad = sorted(wanted.intersection(paths))
        print(f'exclude job {jobid} (sample {sample}, {len(paths)} inputs) for: ' + ', '.join(bad))
    print(f'{len(wanted)} listed file(s) -> {len(jobs)} job(s), {len(inputs)} input file(s) excluded')


if __name__ == '__main__':
    main(sys.argv)
