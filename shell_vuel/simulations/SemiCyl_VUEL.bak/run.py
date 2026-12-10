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

Precision matters: src/abaqus/explicit_definitions.f90 takes its real kind from
vaba_param.inc, and the copy in the project root is the double-precision one,
so the job is submitted with explicitPrecision=DOUBLE_PLUS_PACK to match.
"""

import os

from abaqus import mdb, session
from abaqusConstants import (
    ANALYSIS, DOUBLE_PLUS_PACK, FULL, OFF, DOMAIN, DEFAULT, CONTOURS_ON_DEF,
)

JOB = 'SemiCyl_VUEL'
INPUT = 'model.inp'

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
USER_SUB = os.path.normpath(os.path.join(os.getcwd(), 'vuel.f'))

for required in (INPUT,):
    if not os.path.isfile(os.path.join(os.getcwd(), required)):
        raise SystemExit(
            '%s is not in the working directory (%s).\n'
            'Start CAE from simulations\\SemiCyl_VUEL so VGETOUTDIR points here.'
            % (required, os.getcwd()))

if not os.path.isfile(USER_SUB):
    raise SystemExit('user subroutine not found: %s' % USER_SUB)

if JOB in mdb.jobs:
    del mdb.jobs[JOB]

mdb.JobFromInputFile(
    name=JOB,
    inputFileName=INPUT,
    type=ANALYSIS,
    userSubroutine=USER_SUB,
    explicitPrecision=DOUBLE_PLUS_PACK,
    nodalOutputPrecision=FULL,
    numCpus=1,
    numDomains=1,
    parallelizationMethodExplicit=DOMAIN,
    multiprocessingMode=DEFAULT,
)

mdb.jobs[JOB].submit(consistencyChecking=OFF)
mdb.jobs[JOB].waitForCompletion()

odb = session.openOdb(JOB + '.odb')
viewport = session.viewports[session.currentViewportName]
viewport.setValues(displayedObject=odb)
viewport.odbDisplay.display.setValues(plotState=(CONTOURS_ON_DEF,))
