# -*- coding: utf-8 -*-
"""Join the VU1 state files of a job's MPI ranks into one CSV.

VEXTERNALDB writes the user element state of each MPI process to
<job>_state_r<rank>.csv (docs/vuel-state-output.md). This writes all of
them as <job>_state.csv, sorted by step, increment, element and point.
simulations/*/run.py imports it and calls main() once the job has finished;
for any other job run it standalone:

    abq2019 python abaqus_python/join_state.py <job.odb or job>

Runs under Abaqus Python (2.7 up to Abaqus 2023) as well as Python 3. Values
are copied as text, so they keep every digit the subroutine wrote. A row
that occurs twice for one (kStep, kInc, elem, ip), as after a recovered
analysis, is kept once: the one from the later rank file, or the later row
within a file. The rank files are left in place.
"""
from __future__ import print_function

import csv
import glob
import os
import re
import sys

KEY_COLUMNS = ('kStep', 'kInc', 'elem', 'ip')


def csv_open(path, mode):
    """A file for the csv module: binary in Python 2, newline='' in 3."""
    if sys.version_info[0] < 3:
        return open(path, mode + 'b')
    return open(path, mode, newline='')


def rank_files(stem):
    """<stem>_state_r<rank>.csv, in rank order."""
    pattern = re.compile(re.escape(os.path.basename(stem)) + r'_state_r(\d+)\.csv$')
    ranked = []
    for path in glob.glob(stem + '_state_r*.csv'):
        match = pattern.match(os.path.basename(path))
        if match:
            ranked.append((int(match.group(1)), path))
    return [path for _, path in sorted(ranked)]


def main(path):
    """Join the rank files of the job at `path` (its ODB, or the job name
    with or without directory). Returns the path written, or None if the
    job has no state files."""
    stem = os.path.splitext(os.path.abspath(path))[0]
    parts = rank_files(stem)
    if not parts:
        print('No state files %s_state_r*.csv' % stem)
        return None

    header = None
    rows = {}
    for part in parts:
        f = csv_open(part, 'r')
        try:
            reader = csv.reader(f)
            part_header = next(reader)
            if header is None:
                header = part_header
                key_index = [header.index(name) for name in KEY_COLUMNS]
            elif part_header != header:
                raise ValueError('%s has other columns than %s' % (part, parts[0]))
            for row in reader:
                rows[tuple(int(row[i]) for i in key_index)] = row
        finally:
            f.close()

    out_path = stem + '_state.csv'
    f = csv_open(out_path, 'w')
    try:
        writer = csv.writer(f, lineterminator='\n')
        writer.writerow(header)
        for key in sorted(rows):
            writer.writerow(rows[key])
    finally:
        f.close()

    print('Wrote %s: %d rows from %d rank files' % (out_path, len(rows), len(parts)))
    return out_path


if __name__ == '__main__':
    if len(sys.argv) != 2:
        raise SystemExit('usage: abaqus python join_state.py <job.odb or job>')
    main(sys.argv[1])
