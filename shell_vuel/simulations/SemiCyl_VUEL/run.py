"""Run model.inp with the VUEL shell element and show the result in Abaqus/CAE.

    cd simulations\\SemiCyl_VUEL
    abaqus cae script=run.py

`abaqus cae script=...` opens the GUI and executes this file in it. The job is
submitted from CAE's working directory, which is where you started it -- and it
has to be this one, because model.inp is resolved relative to it. Materials are
compiled into the subroutine from materials.json (`just abq-cae script=run.py` does this),
so no material files are read at run time.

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

# The single file Abaqus compiles: every module under src/ (including the
# fypp-expanded ones under src/_generated/), concatenated in dependency order
# by tools/amalgamate.py. Regenerate it after touching any source, from the
# project root:
#
#     just amalgamate
#
# The .for suffix is required by CAE, which checks the extension itself and
# accepts only .f, .for or .obj -- it rejects .f90 with "user subroutine file
# must have .f or .for or .obj extension" before the compiler is ever invoked.
# The command-line driver takes either. The generated file opens with
# !DIR$ FREEFORM so the fixed-form suffix does not change how the free-form
# sources are parsed.
#
# Path built from the working directory rather than __file__, which CAE does
# not define for `script=`.
USER_SUB = os.path.normpath(os.path.join(os.getcwd(), '..', '..', 'dist', 'amalgamated.for'))

if not os.path.isfile(os.path.join(os.getcwd(), INPUT)):
    raise SystemExit(
        '%s is not in the working directory (%s).\n'
        'Start CAE from simulations\\SemiCyl_VUEL.'
        % (INPUT, os.getcwd()))

if not os.path.isfile(USER_SUB):
    # dist/ is gitignored, so a fresh clone has no generated file at all --
    # this is the expected first-run failure, not a broken checkout.
    raise SystemExit(
        'user subroutine not found: %s\n'
        'Generate it from the project root:\n'
        '    just amalgamate'
        % USER_SUB)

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
