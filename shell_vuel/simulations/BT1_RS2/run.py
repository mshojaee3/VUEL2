# -*- coding: utf-8 -*-
"""Prepare the BT1 job input, run Abaqus, and export the results.
From the simulation folder:
    just abq-cae noGUI=run.py
    just abq-cae script=run.py
"""
from __future__ import print_function
import os
import re
from abaqus import mdb
from abaqusConstants import ANALYSIS, SINGLE, DOMAIN, DEFAULT, OFF

INPUT = 'BT1_RS2_VUEL.inp'
JOB = 'BT1_RS2_VUEL_run'
JOB_INPUT = JOB + '.inp'
USER_SUB = 'amalgamated.for'

SLOT = 1
N_STATE_INTERVALS = 100  # VUEL intervals per step and history outputs

EXPLICIT_PRECISION = SINGLE
NODAL_OUTPUT_PRECISION = SINGLE
NUM_CPUS = 8
NUM_DOMAINS = 8

EXPORT_HISTORY = True
EXPORT_VTK = True
EXPORT_VUEL_STATE = True

input_path = os.path.abspath(INPUT)
job_input_path = os.path.abspath(JOB_INPUT)
user_sub_path = os.path.abspath(USER_SUB)
# Reads the input and replaces the slot,N_state_Intervals and time interval
with open(input_path, 'rb') as stream:
    source_text = stream.read().decode('latin-1')

step = re.search(
    r'^\*Dynamic,[ \t]*Explicit[^\r\n]*\r?\n[^,\r\n]*,([^,\r\n]+)',
    source_text,
    flags=re.IGNORECASE | re.MULTILINE,
)
step_time = float(step.group(1))
history_interval = step_time / float(N_STATE_INTERVALS)

generated = re.sub(
    r'^(\*UEL Property, elset=USERELS\r?\n[ \t]*)[0-9]+,[ \t]*[0-9]+',
    lambda match: match.group(1) + '%d, %d' % (SLOT, N_STATE_INTERVALS),
    source_text,
    count=1,
    flags=re.IGNORECASE | re.MULTILINE,
)

generated = re.sub(
    r'^(\*Output, history, time interval=)[^,\r\n]+',
    lambda match: match.group(1) + '%.15g' % history_interval,
    generated,
    flags=re.IGNORECASE | re.MULTILINE,
)

with open(job_input_path, 'wb') as stream:
    stream.write(generated.encode('latin-1'))

#run job
job = mdb.JobFromInputFile(
    name=JOB,
    inputFileName=job_input_path,
    type=ANALYSIS,
    userSubroutine=user_sub_path,
    explicitPrecision=EXPLICIT_PRECISION,
    nodalOutputPrecision=NODAL_OUTPUT_PRECISION,
    parallelizationMethodExplicit=DOMAIN,
    multiprocessingMode=DEFAULT,
    numDomains=NUM_DOMAINS,
    numCpus=NUM_CPUS,
)

job.submit(consistencyChecking=OFF)
job.waitForCompletion()

ODB = os.path.abspath(JOB + '.odb')

if EXPORT_HISTORY:
    import odb_hist_to_csv
    history_file = odb_hist_to_csv.main(ODB)
    print('Saved history CSV: %s' % history_file)

if EXPORT_VTK:
    import odb_to_vtu
    odb_to_vtu.main(ODB)
    print('Saved VTK time series.')

if EXPORT_VUEL_STATE:
    import join_state
    state_file = join_state.main(ODB)
