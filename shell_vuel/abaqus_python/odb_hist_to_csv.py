# -*- coding: utf-8 -*-
"""Export the real-valued history outputs of an ODB to one wide CSV.

simulations/*/run.py imports it and calls main() once the job has finished;
for any other ODB run it standalone:

    abq2019 python abaqus_python/odb_hist_to_csv.py <job.odb> [output.csv]

Writes <job>_history.csv next to the ODB unless an output path is given, and
replaces an existing file.

One row per step and recorded time, with the columns step, total_time and one
column per variable and location:

    <VAR>                                                whole model
    <VAR>@set=<SET>                                      element set
    <VAR>@<INSTANCE>.N<node>                             node
    <VAR>@<INSTANCE>.E<element>.I<ip>[.S<section point>] integration point

Other region types use their history region key with whitespace replaced by
underscores. The last time of a step and the first of the next share a
total_time but keep separate rows. Times are matched exactly within a step,
without interpolation or rounding; missing values are blank. Several samples of
an output at one time, as when single-precision times collide, keep separate
rows in recorded order, and a warning reports them.

A repeated output, such as 'RF2 (Repeated: key = Step-Load, 43)' for a node in
two history requests of RF2, shares the column of its variable. Different values
of an output and its repeat abort the export. Only TIME-domain steps are
supported.
"""
from __future__ import print_function

import csv
import os
import sys

from abaqusConstants import INTEGRATION_POINT, NODAL, TIME, WHOLE_MODEL, WHOLE_REGION
from odbAccess import openOdb

REPEATED_MARK = ' (Repeated:'


def csv_open(path):
    """A file for the csv module: binary in Python 2, newline='' in 3."""
    if sys.version_info[0] < 3:
        return open(path, 'wb')
    return open(path, 'w', encoding='utf-8', newline='')


def cell(value):
    """`value` as a CSV cell: Python 2 csv only takes encoded text."""
    if sys.version_info[0] < 3:
        if isinstance(value, unicode):
            return value.encode('utf-8')
    return value


def same_value(a, b):
    """Whether two samples agree, with NaN agreeing with NaN."""
    return a == b or (a != a and b != b)


def locate(key, region):
    """(column suffix, sort key) of the history region `region` named `key`."""
    point = region.point
    if point.position == WHOLE_MODEL:
        return '', (0, '', 0, 0, 0)
    if point.position == WHOLE_REGION:
        set_name = point.region.name
        return '@set=%s' % set_name, (1, set_name, 0, 0, 0)
    if point.position == NODAL:
        instance = point.instance.name
        label = point.node.label
        return '@%s.N%d' % (instance, label), (2, instance, label, 0, 0)
    if point.position == INTEGRATION_POINT:
        instance = point.instance.name
        label = point.element.label
        ip = point.ipNumber
        suffix = '@%s.E%d.I%d' % (instance, label, ip)
        section = 0
        if point.sectionPoint is not None:
            section = point.sectionPoint.number
            suffix += '.S%d' % section
        return suffix, (3, instance, label, ip, section)
    return '@' + '_'.join(key.split()), (4, key, 0, 0, 0)


def read_history(odb, variables=None):
    """(sorted column names, [(step name, step start time, table)]).

    A table maps (step time, occurrence) to {column name: value}, where occurrence
    counts the samples of an output at that time in recorded order. `variables`
    limits the export to these variable names, None exports every variable.
    """
    columns = {}
    region_of_suffix = {}
    steps = []
    for step_name in odb.steps.keys():
        step = odb.steps[step_name]
        if step.domain != TIME:
            raise ValueError('Step %r is %s, not TIME; time column would be misleading.' %
                             (step_name, step.domain))
        print('Reading step: %s' % step_name)
        table = {}
        for key in step.historyRegions.keys():
            region = step.historyRegions[key]
            suffix, order = locate(key, region)
            if region_of_suffix.setdefault(suffix, key) != key:
                raise ValueError('Regions %r and %r map to the same columns.' %
                                 (region_of_suffix[suffix], key))
            for name in region.historyOutputs.keys():
                variable = name.split(REPEATED_MARK)[0]
                if variables is not None and variable not in variables:
                    continue
                history = region.historyOutputs[name]
                if history.conjugateData:
                    raise ValueError('Complex history is not supported: %s / %s / %s' %
                                     (step_name, key, name))
                column = variable + suffix
                columns[column] = order + (variable,)
                occurrences = {}
                for time, value in history.data:
                    occurrence = occurrences.get(time, 0)
                    occurrences[time] = occurrence + 1
                    row = table.setdefault((time, occurrence), {})
                    if not same_value(row.setdefault(column, value), value):
                        raise ValueError('Output and repeat differ at time %r in %s / %s / %s; '
                                         'refusing to discard samples.' %
                                         (time, step_name, key, name))
        repeated_times = [time for time, occurrence in table if occurrence > 0]
        if repeated_times:
            print('WARNING: %d row(s) of step %s repeat an earlier time, first at %r; '
                  'all samples are kept.' % (len(repeated_times), step_name, min(repeated_times)))
        steps.append((step_name, step.totalTime, table))
    if not columns:
        raise ValueError('No matching saved history outputs were found.')
    return sorted(columns, key=columns.get), steps


def export(odb, writer, variables=None):
    """Write the header and rows; returns (rows, variable columns)."""
    names, steps = read_history(odb, variables)
    writer.writerow([cell(x) for x in ['step', 'total_time'] + names])
    row_count = 0
    for step_name, start_time, table in steps:
        for time, occurrence in sorted(table):
            values = table[(time, occurrence)]
            row = [step_name, format(start_time + time, '.17g')]
            for name in names:
                row.append(format(values[name], '.17g') if name in values else '')
            writer.writerow([cell(x) for x in row])
            row_count += 1
    return row_count, len(names)


def main(odb_path, output_path=None, variables=None, delimiter=','):
    """Export the ODB at `odb_path`; returns the path written.

    The CSV is built in a temporary file, so a failed export leaves an existing
    output untouched. See read_history() for `variables`.
    """
    odb_path = os.path.abspath(odb_path)
    output_path = os.path.abspath(output_path or os.path.splitext(odb_path)[0] + '_history.csv')
    if os.path.normcase(odb_path) == os.path.normcase(output_path):
        raise ValueError('Output must not be the input ODB.')
    temp_path = output_path + '.tmp'
    odb = openOdb(path=odb_path, readOnly=True)
    try:
        with csv_open(temp_path) as handle:
            writer = csv.writer(handle, delimiter=delimiter, lineterminator='\n')
            counts = export(odb, writer, variables)
    except Exception:
        if os.path.exists(temp_path):
            os.remove(temp_path)
        raise
    finally:
        odb.close()
    # os.rename does not replace a file on Windows, and Python 2 has no os.replace.
    if os.path.exists(output_path):
        os.remove(output_path)
    os.rename(temp_path, output_path)
    print('Saved: %s' % output_path)
    print('Data rows: %d; variable columns: %d' % counts)
    print('Time is TOTAL TIME; blank cells mean no saved sample for that column/time.')
    return output_path


if __name__ == '__main__':
    if len(sys.argv) not in (2, 3):
        raise SystemExit('usage: abaqus python odb_hist_to_csv.py <job.odb> [output.csv]')
    main(*sys.argv[1:])
