"""Run model.inp with the VUEL shell element and show the result in Abaqus/CAE.

    cd simulations\\SemiCyl_VUEL
    abaqus cae script=run.py

`abaqus cae script=...` opens the GUI and executes this file in it. The job is
submitted from CAE's working directory, which is where you started it -- and it
has to be this one, because VEXTERNALDB resolves material.mat relative to the
job directory reported by VGETOUTDIR.

The analysis is quasi-static by dynamic relaxation: the load is ramped over
100 s of step time with a stable increment near 1.0e-4 s, so expect on the
order of 10^6 increments and a few minutes of wallclock. To watch it move
without waiting, shorten the step time on the data line after
`*Dynamic, Explicit` in a copy of the input -- 2 s runs in about 8 s, at 2% of
the ramped load.

Precision: single, to match simulations/SemiCyl/latest so the two runs compare
directly. `vuel_v2.f` includes vaba_param.inc bare, and the Abaqus job driver
stages the precision-matched copy into the directory it compiles in, so the
interface arrays follow EXPLICIT_PRECISION on their own -- nothing to switch by
hand. Only the interface follows it, though: this element declares its own
locals `double precision` outright, so its internals stay double either way,
where `latest` takes everything from kinds.wp and so follows the setting.
"""

import os

from abaqus import mdb, session
from abaqusConstants import (
    ANALYSIS, OFF, DOMAIN, DEFAULT, CONTOURS_ON_DEF, SINGLE,
)

JOB = 'SemiCyl_VUEL_v2'
INPUT = 'SemiCyl_VUEL_v2.inp'

# ---- Job settings, kept in step with simulations/SemiCyl/latest --------------
# Any of these that differs between the two makes the results incomparable.
EXPLICIT_PRECISION     = SINGLE
NODAL_OUTPUT_PRECISION = SINGLE
NUM_CPUS    = 4
NUM_DOMAINS = 4

# The single file Abaqus compiles: an fpp aggregator that #includes every
# module in dependency order.
#
# The .f suffix is required by CAE, which checks the extension itself and
# accepts only .f, .for or .obj -- it rejects .f90 with "user subroutine file
# must have .f or .for or .obj extension" before the compiler is ever invoked.
# The command-line driver takes either. all.f opens with !DIR$ FREEFORM so the
# fixed-form suffix does not change how the free-form sources are parsed.
#
# Path built from the working directory rather than __file__, which CAE does
# not define for `script=`.
USER_SUB = os.path.normpath(os.path.join(os.getcwd(), 'vuel_v2.f'))

ABAQUS_PYTHON_DIR = os.path.normpath(
    os.path.join(os.getcwd(), '..', '..', '..', 'abaqus_python'))

for required in (INPUT,):
    if not os.path.isfile(os.path.join(os.getcwd(), required)):
        raise SystemExit(
            '%s is not in the working directory (%s).\n'
            'Start CAE from simulations\\SemiCyl_VUEL so VGETOUTDIR points here.'
            % (required, os.getcwd()))

if not os.path.isfile(USER_SUB):
    raise SystemExit('user subroutine not found: %s' % USER_SUB)


# -----------------------------------------------------------------------------
# Job: run it.
# -----------------------------------------------------------------------------
if JOB in mdb.jobs:
    del mdb.jobs[JOB]

mdb.JobFromInputFile(
    name=JOB,
    inputFileName=INPUT,
    type=ANALYSIS,
    userSubroutine=USER_SUB,
    explicitPrecision=EXPLICIT_PRECISION,
    nodalOutputPrecision=NODAL_OUTPUT_PRECISION,
    numCpus=NUM_CPUS,
    numDomains=NUM_DOMAINS,
    parallelizationMethodExplicit=DOMAIN,
    multiprocessingMode=DEFAULT,
)

mdb.jobs[JOB].submit(consistencyChecking=OFF)
mdb.jobs[JOB].waitForCompletion()

# -----------------------------------------------------------------------------
# Export energies, connectivity and nodal displacements
# -----------------------------------------------------------------------------

from odbAccess import openOdb
import csv
import os

# ---------------------------------------------------------------------
# Open ODB
# ---------------------------------------------------------------------

ODB = JOB + '.odb'

print('Opening ODB : %s' % ODB)

odb = openOdb(path=ODB, readOnly=True)

stepName = odb.steps.keys()[0]
step = odb.steps[stepName]

# ---------------------------------------------------------------------
# helper for Python2/Python3
# ---------------------------------------------------------------------

def csv_open(filename):
    try:
        return open(filename, 'w', newline='')
    except TypeError:
        return open(filename, 'wb')

# =====================================================================
# ENERGY HISTORY
# =====================================================================

print('Writing energy history...')

energyFile = JOB + '_energies.csv'

hist = step.historyRegions['Assembly ASSEMBLY']

energyVars = ['ALLIE','ALLKE','ALLAE','ALLWK']

f = csv_open(energyFile)
writer = csv.writer(f)

header = ['Time']

availableVars = []

for var in energyVars:
    if var in hist.historyOutputs.keys():
        header.append(var)
        availableVars.append(var)

writer.writerow(header)

if len(availableVars):
    n = len(hist.historyOutputs[availableVars[0]].data)
    for i in range(n):
        row = [hist.historyOutputs[availableVars[0]].data[i][0]]
        for var in availableVars:
            row.append(hist.historyOutputs[var].data[i][1])
        writer.writerow(row)

f.close()

print('Saved : %s' % energyFile)

odb.close()

# =====================================================================
# VTK TIME SERIES (<job>.pvd + <job>_vtu/), for ParaView and
# notebooks/odb_displacement.ipynb
# =====================================================================

import sys
sys.path.insert(0, ABAQUS_PYTHON_DIR)
import odb_to_vtu

odb_to_vtu.main(ODB)

print('Saved : VTK *.pvd and *.vtk outputs.')


odb = session.openOdb(JOB + '.odb')
viewport = session.viewports[session.currentViewportName]
viewport.setValues(displayedObject=odb)
viewport.odbDisplay.display.setValues(plotState=(CONTOURS_ON_DEF,))
