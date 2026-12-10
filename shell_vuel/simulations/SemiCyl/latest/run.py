# -*- coding: utf-8 -*-
# =============================================================================
from abaqus import *
from abaqusConstants import *
from caeModules import *
from driverUtils import executeOnCaeStartup

executeOnCaeStartup()

import os

import regionToolset
import mesh

# -----------------------------------------------------------------------------
# Element choice
#   'S4R' : Abaqus built-in shell (reference solution)
#   'VU1' : shell_vuel user element; the mesh is built with S4R and switched to
#           VU1 through the keyword block just before the job is created.
# -----------------------------------------------------------------------------
ELEMENT = 'VU1'
SLOT    = 2         # VU1 only: material registry slot (jprops(1)), see materials.json

assert ELEMENT in ('S4R', 'VU1'), 'ELEMENT must be S4R or VU1, got %r' % ELEMENT
USE_VUEL = (ELEMENT == 'VU1')

# VARIABLES= of *User Element: 5 integration points x (16 + nstatev), i.e.
# eps(8) and sig(8) plus the state of the material in SLOT, then 36 for the
# nodal rotations. 116 is the minimum for a material without state (nstatev = 0).
N_SVARS = 116

# VU1 only: evenly spaced intervals per step at which the user element state is
# written (jprops(2), see docs/vuel-state-output.md). Also the number of ODB
# field-output intervals, so the two land on the same increments. 0 = off, and
# the field output keeps the Abaqus default.
N_STATE_INTERVALS = 20

# ---- Job settings, shared by both elements ------------------------------------
# Same precision for both so the two runs stay comparable, and kept in step with
# simulations/SemiCyl/v2 so that comparison holds too. Nothing to switch by hand
# for VU1: the Abaqus job driver stages the precision-matched vaba_param.inc into
# the directory it compiles in, and kinds.wp takes its kind from there, so the
# whole subroutine follows this setting.
EXPLICIT_PRECISION     = SINGLE # SINGLE/DOUBLE_PLUS_PACK
NODAL_OUTPUT_PRECISION = SINGLE # SINGLE/FULL
NUM_CPUS    = 8
NUM_DOMAINS = 8

# The single user-subroutine file Abaqus compiles, written by `just amalgamate`
# (which `just abq-cae` runs first). Built from the working directory: CAE does
# not define __file__ for script=.
USER_SUB = 'amalgamated.for'

if USE_VUEL and not os.path.isfile(USER_SUB):
    raise SystemExit('user subroutine not found: %s\n'
                     'Generate it from the project root with `just amalgamate`.'
                     % USER_SUB)

# -----------------------------------------------------------------------------
# Parameters
# -----------------------------------------------------------------------------
modelName = 'SemiCyl_VU1_slot%d' % SLOT if USE_VUEL else 'SemiCyl_Explicit'
partName  = 'SemiCyl'
jobName   = 'SemiCyl_VU1_slot%d' % SLOT if USE_VUEL else 'SemiCyl_Explicit'

# ---- Geometry / material -----------------------------------------------------
# ONLY USED FOR S4R. The user element reads `materials.json` instead.
# Sze et al. isotropic benchmark
R         = 1.016
L         = 3.048
thickness = 0.03
E         = 2.0685e7
nu        = 0.3
rho       = 1.0e3
# Rayleigh damping of the S4R, the same as the user element's in
# src/element/shell4_core.fypp: alpha = DAMP_TRANS = DAMP_ROT, beta = DAMP_BETA.
# Material damping:
#   http://130.149.89.49:2080/v2016/books/usb/default.htm?startat=pt05ch26s01abm51.html
# Damping object:
#   http://130.149.89.49:2080/v2016/books/ker/default.htm?startat=pt01ch29pyo35.html
alpha     = 0.0        # mass proportional, multiplies the lumped mass matrix
beta      = 0.0         # stiffness proportional, keep it of the order of the stable dt

# Load
Pmax = -2000

# ---- Mesh --------------------------------------------------------------------
# nCirc MUST be EVEN so a node lands exactly on the apex (0, -R, .).
nCirc = 40              # elements around the semicircle
nLong = 40               # elements along the axis (Z)

# ---- step ----------------------------------------------------------
stepTime = 100          # 100 -> long ramp -> quasi-static


tol = 1.0e-5

# Fail fast with a clear message if nCirc is odd.
assert nCirc % 2 == 0, \
    'nCirc must be EVEN so a node lands on the apex (0, -R). Got nCirc=%d.' % nCirc

# -----------------------------------------------------------------------------
# Model
# -----------------------------------------------------------------------------
if modelName in mdb.models.keys():
    del mdb.models[modelName]

model = mdb.Model(name=modelName, modelType=STANDARD_EXPLICIT)

# -----------------------------------------------------------------------------
# Part: lower half-circle extruded along +Z.
# In Abaqus/CAE, ArcByCenterEnds direction=COUNTERCLOCKWISE from (-R,0) to
# (R,0) sweeps through (0, -R): a "smile", apex at the bottom.
# -----------------------------------------------------------------------------
sk = model.ConstrainedSketch(name='__profile__', sheetSize=4.0 * R)
sk.ArcByCenterEnds(
    center=(0.0, 0.0),
    point1=(-R, 0.0),
    point2=( R, 0.0),
    direction=COUNTERCLOCKWISE   # -> apex at (0, -R)
)

part = model.Part(name=partName, dimensionality=THREE_D, type=DEFORMABLE_BODY)
part.BaseShellExtrude(sketch=sk, depth=L)
del sk

# -----------------------------------------------------------------------------
# Material + homogeneous shell section (isotropic).
# Only assigned for S4R: VU1 elements must not get a section (CAE would write a
# *Shell Section for them), their material comes from the registry slot.
# -----------------------------------------------------------------------------
mat = model.Material(name='Material')
mat.Elastic(table=((E, nu),))
mat.Density(table=((rho,),))
if not USE_VUEL:
    mat.Damping(alpha=alpha, beta=beta)

model.HomogeneousShellSection(
    name='Section-1',
    preIntegrate=OFF,
    material='Material',
    thicknessType=UNIFORM,
    thickness=thickness,
    thicknessField='',
    idealization=NO_IDEALIZATION,
    poissonDefinition=DEFAULT,
    thicknessModulus=None,
    temperature=GRADIENT,
    useDensity=OFF,
    integrationRule=SIMPSON,
    numIntPts=5
)

if not USE_VUEL:
    allFaces   = part.faces[:]
    faceRegion = regionToolset.Region(faces=allFaces)
    part.SectionAssignment(
        region=faceRegion,
        sectionName='Section-1',
        offset=0.0,
        offsetType=MIDDLE_SURFACE,
        offsetField='',
        thicknessAssignment=FROM_SECTION
    )

# -----------------------------------------------------------------------------
# Assembly
# -----------------------------------------------------------------------------
assembly = model.rootAssembly
assembly.DatumCsysByDefault(CARTESIAN)
inst = assembly.Instance(name=partName + '-1', part=part, dependent=ON)

# -----------------------------------------------------------------------------
# Edge sets (findAt at each edge's geometric midpoint)
# -----------------------------------------------------------------------------
clampedEdge = inst.edges.findAt(((0.0, -R, 0.0),))
freeEdge    = inst.edges.findAt(((0.0, -R, L  ),))
longEdgeL   = inst.edges.findAt(((-R, 0.0, 0.5 * L),))
longEdgeR   = inst.edges.findAt((( R, 0.0, 0.5 * L),))

assembly.Set(name='Set-Clamped',   edges=clampedEdge)
assembly.Set(name='Set-Free',      edges=freeEdge)
assembly.Set(name='Set-LongEdges', edges=longEdgeL + longEdgeR)

# -----------------------------------------------------------------------------
# Step: Abaqus/Explicit + smooth ramp (both survive the VU1 patch)
# -----------------------------------------------------------------------------
model.ExplicitDynamicsStep(
    name='Step-Load',
    previous='Initial',
    timePeriod=stepTime,
    nlgeom=ON,
    improvedDtMethod=ON
)

# # smooth=0.0 -> zero velocity AND acceleration at both ends; kills tip ringing.
# model.TabularAmplitude(
#     name='Amp-1',
#     timeSpan=STEP,
#     smooth=0.0,
#     data=((0.0, 0.0), (stepTime, 1.0))
# )

# Smooth-step ramp: zero slope at both ends; reduces tip ringing.
model.SmoothStepAmplitude(
    name='Amp-1',
    timeSpan=STEP,
    data=((0.0, 0.0),
          (stepTime, 1.0))
)


# -----------------------------------------------------------------------------
# Boundary conditions
#   1) Clamped curved edge at Z = 0 : all 6 DOF = 0.
#   2) Longitudinal edges (Y = 0, X = +-R): symmetry about Y = 0 (YSYMM),
#                                           U2 = UR1 = UR3 = 0.
# -----------------------------------------------------------------------------
model.EncastreBC(
    name='BC-Clamp',
    createStepName='Initial',
    region=assembly.sets['Set-Clamped'],
    localCsys=None
)

model.DisplacementBC(
    name='BC-LongEdges',
    createStepName='Initial',
    region=assembly.sets['Set-LongEdges'],
    u1=UNSET, u2=0.0, u3=UNSET,
    ur1=0.0, ur2=UNSET, ur3=0.0,
    amplitude=UNSET, fixed=OFF, distributionType=UNIFORM,
    fieldName='', localCsys=None
)

# -----------------------------------------------------------------------------
# Mesh: structured quad, S4R from the EXPLICIT library.
# -----------------------------------------------------------------------------
part.setMeshControls(regions=part.faces, technique=STRUCTURED, elemShape=QUAD)

# Seed the two circumferential arcs (Z = 0 and Z = L)
part.seedEdgeByNumber(
    edges=part.edges.findAt(((0.0, -R, 0.0),),
                            ((0.0, -R, L  ),)),
    number=nCirc, constraint=FINER
)
# Seed the two longitudinal straight edges
part.seedEdgeByNumber(
    edges=part.edges.findAt(((-R, 0.0, 0.5 * L),),
                            (( R, 0.0, 0.5 * L),)),
    number=nLong, constraint=FINER
)

elemType = mesh.ElemType(
    elemCode=S4R,
    elemLibrary=EXPLICIT,
    secondOrderAccuracy=OFF,
    hourglassControl=DEFAULT
)
part.setElementType(regions=(part.faces,), elemTypes=(elemType,))
part.generateMesh()

if USE_VUEL:
    # The *UEL Property added below applies to this element set.
    part.Set(name='USERELS', elements=part.elements)

assembly.regenerate()

# -----------------------------------------------------------------------------
# Load node = apex of the free edge (0, -R, L).
# Robust: take all free-edge nodes (Z = L) and pick the one closest to the
# apex, then verify it is actually on it.
# -----------------------------------------------------------------------------
freeEdgeNodes = inst.nodes.getByBoundingBox(
    xMin=-R - tol, xMax=R + tol,
    yMin=-R - tol, yMax=tol,
    zMin=L - tol,  zMax=L + tol
)
if len(freeEdgeNodes) == 0:
    raise RuntimeError('No nodes found on the free edge (Z = L).')

apex   = (0.0, -R, L)
best   = None
bestd2 = None
for nd in freeEdgeNodes:
    c  = nd.coordinates
    d2 = (c[0]-apex[0])**2 + (c[1]-apex[1])**2 + (c[2]-apex[2])**2
    if bestd2 is None or d2 < bestd2:
        bestd2 = d2
        best   = nd

bestDist = bestd2 ** 0.5

if bestDist > 1.0e-3:
    raise RuntimeError(
        'Closest free-edge node is %.4e from apex (0,-R,L) -- too far. '
        'nCirc must be EVEN so a node lands on the apex (nCirc=%d).'
        % (bestDist, nCirc)
    )

loadNodes = inst.nodes.sequenceFromLabels((best.label,))
assembly.Set(name='Set-LoadPoint', nodes=loadNodes)
print('Load node label = %d at (%.6g, %.6g, %.6g), dist from apex = %.3e'
      % (best.label, best.coordinates[0], best.coordinates[1],
         best.coordinates[2], bestDist))

PA = -Pmax   # cf2 negative -> -Y (downward)
model.ConcentratedForce(
    name='CF-PinchA',
    createStepName='Step-Load',
    region=assembly.sets['Set-LoadPoint'],
    cf2=PA,
    amplitude='Amp-1',
    distributionType=UNIFORM,
    field='', localCsys=None
)


# -----------------------------------------------------------------------------
# Field output: the default request the step created (PRESELECT), at the
# intervals of the VU1 state output. Element output (SDV) is not requested: Abaqus
# writes none for user elements; their state comes from VEXTERNALDB instead.
# -----------------------------------------------------------------------------
if N_STATE_INTERVALS > 0:
    model.fieldOutputRequests['F-Output-1'].setValues(numIntervals=N_STATE_INTERVALS)

# -----------------------------------------------------------------------------
# History output
#   1) Point A displacement / rotation history
#   2) Whole-model energy history
# -----------------------------------------------------------------------------

print('Configuring history output requests...')

# Access the history-output repository through mdb.models
modelObj = mdb.models[modelName]

# Remove existing requests if present
if hasattr(modelObj, 'historyOutputRequests'):
    for name in ('H-Output-1', 'H-Output-LoadPoint', 'H-Output-Energies',
                 'H-Output-ReactClamped', 'H-Output-ReactLongEdges'):
        if name in modelObj.historyOutputRequests.keys():
            del modelObj.historyOutputRequests[name]


# -----------------------------------------------------------------------------
# Point A displacement / rotation history.
# No RF here: the load point carries no boundary condition, and RF is the force
# that enforces a constraint, so RF* at this node is identically zero. The
# applied CF is reconstructed from the amplitude instead, see smooth_step below.
# -----------------------------------------------------------------------------
mdb.models[modelName].HistoryOutputRequest(
    name='H-Output-LoadPoint',
    createStepName='Step-Load',
    region=assembly.sets['Set-LoadPoint'],
    variables=('U1', 'U2', 'U3', 'UR1', 'UR2', 'UR3')
)

# -----------------------------------------------------------------------------
# Reactions at the constrained nodes. Summed over both sets, RF2 balances the
# applied load minus the inertia of the shell: the quasi-static check.
# -----------------------------------------------------------------------------
mdb.models[modelName].HistoryOutputRequest(
    name='H-Output-ReactClamped',
    createStepName='Step-Load',
    region=assembly.sets['Set-Clamped'],
    variables=('RF1', 'RF2', 'RF3')
)

mdb.models[modelName].HistoryOutputRequest(
    name='H-Output-ReactLongEdges',
    createStepName='Step-Load',
    region=assembly.sets['Set-LongEdges'],
    variables=('RF2',)
)


# -----------------------------------------------------------------------------
# Whole-model energy history
# -----------------------------------------------------------------------------
mdb.models[modelName].HistoryOutputRequest(
    name='H-Output-Energies',
    createStepName='Step-Load',
    variables=('ALLIE', 'ALLKE', 'ALLAE', 'ALLWK')
)

print('History output requests configured.')


# -----------------------------------------------------------------------------
# VU1: swap the S4R elements for the user element via the keyword block.
# Must come after every other model change: keyword edits are tied to block
# positions, and CAE may drop them if the model is modified afterwards.
# -----------------------------------------------------------------------------
if USE_VUEL:
    kb = model.keywordBlock
    kb.synchVersions(storeNodesAndElements=True)  # exposes the *Element block

    blocks = kb.sieBlocks
    iElem = [i for i, b in enumerate(blocks)
             if b.lower().startswith('*element, type=s4r')]
    if len(iElem) != 1:
        raise RuntimeError('expected one S4R *Element block, found %d' % len(iElem))
    iElem = iElem[0]
    kb.replace(iElem, blocks[iElem].replace('type=S4R', 'type=VU1', 1))
    # insert(i, text) places text after block i, i.e. just before *Element.
    kb.insert(iElem - 1,
              '*User Element, type=VU1, nodes=4, coordinates=3, '
              'i properties=2, variables=%d\n1, 2, 3, 4, 5, 6' % N_SVARS)

    iEnd = [i for i, b in enumerate(kb.sieBlocks)
            if b.lower().startswith('*end part')][0]
    kb.insert(iEnd - 1, '*UEL Property, elset=USERELS\n%d, %d'
              % (SLOT, N_STATE_INTERVALS))

# -----------------------------------------------------------------------------
# Job: write the INP, then run it.
# -----------------------------------------------------------------------------
if USE_VUEL:
    description = ('Clamped semi-cylindrical shell under point load '
                   '(VU1 user element, slot %d)' % SLOT)
else:
    description = ('Clamped semi-cylindrical shell under point load '
                   '(Explicit S4R reference)')

mdb.Job(
    name=jobName,
    model=modelName,
    type=ANALYSIS,
    userSubroutine=USER_SUB if USE_VUEL else '',
    explicitPrecision=EXPLICIT_PRECISION,
    nodalOutputPrecision=NODAL_OUTPUT_PRECISION,
    description=description,
    parallelizationMethodExplicit=DOMAIN,
    multiprocessingMode=DEFAULT,
    numDomains=NUM_DOMAINS,
    numCpus=NUM_CPUS
)

# This is the file Main_end_shear_VUEL.m patches into vuel_run.inp:
mdb.jobs[jobName].writeInput(consistencyChecking=OFF)

# ---- optional S4R reference run + CSV export (safe to comment out) -----------
job = mdb.jobs[jobName]
job.submit(consistencyChecking=OFF)
job.waitForCompletion()

ODB = jobName + '.odb'

# =====================================================================
# VTK TIME SERIES (<job>.pvd + <job>_vtu/), for ParaView and
# notebooks/odb_displacement.ipynb
# =====================================================================

import odb_to_vtu

odb_to_vtu.main(ODB)

print('Saved : VTK *.pvd and *.vtk outputs.')

# =====================================================================
# HISTORY TIME SERIES (<job>_history.csv)
# =====================================================================

import csv

import odb_hist_to_csv

historyFile = odb_hist_to_csv.main(ODB)

f = open(historyFile)
rows = list(csv.reader(f))
f.close()

# SumRF2: every node carrying an RF2 request, the clamped edge and the long edges.
# The load point itself has no boundary condition, so its own reaction is zero.
# Equilibrium makes the applied load -SumRF2 up to the inertia of the shell, which
# ALLKE/ALLIE bound. Blank in a row without a sample at every one of these nodes.
rfColumns = [i for i, name in enumerate(rows[0]) if name.startswith('RF2@')]

# Binary in Python 2, newline='' in 3, so the line endings stay '\n'.
try:
    f = open(historyFile, 'w', newline='')
except TypeError:
    f = open(historyFile, 'wb')
writer = csv.writer(f, lineterminator='\n')
writer.writerow(rows[0] + ['SumRF2'])
for row in rows[1:]:
    cells = [row[i] for i in rfColumns]
    if '' in cells:
        total = ''
    else:
        # Accumulated in a loop: the CAE namespace shadows the builtin sum with
        # a version that rejects generators.
        total = 0.0
        for value in cells:
            total += float(value)
        total = '%.17g' % total
    writer.writerow(row + [total])
f.close()

print('Saved : HISTORY *.csv outputs')

# =====================================================================
# VU1 STATE (<job>_state.csv): the per-rank files VEXTERNALDB wrote,
# joined into one table
# =====================================================================

if USE_VUEL:
    import join_state

    join_state.main(ODB)
