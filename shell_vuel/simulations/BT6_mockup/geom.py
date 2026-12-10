from abaqus import *
from abaqusConstants import *

import regionToolset

model_name = "BT6-mockup"
model = mdb.Model(name=model_name)

cover_size_x = 10.0
cover_size_y = 10.0
cover_size_z = 2.0
gap = 3.0
glue_size_x = 8.0
glue_size_y = 2.0
glue_size_z = 0.1
glue_center_offset = 2.0
bracket_size_z = 0.3
panel_size_z = 0.2


#------------------------------------------------------------------------------
# Part 1: Cover 1
# -----------------------------------------------------------------------------

sketch_1 = model.ConstrainedSketch(name="cover_1_sketch", sheetSize=200)
sketch_1.rectangle(point1=(0.0, 0.0), point2=(cover_size_x, cover_size_y))

part_1 = model.Part(name="cover_1", dimensionality=THREE_D, type=DEFORMABLE_BODY)
part_1.BaseSolidExtrude(sketch=sketch_1, depth=cover_size_z)

#------------------------------------------------------------------------------
# Parts 2 : Glue
# -----------------------------------------------------------------------------

sketch_2 = model.ConstrainedSketch(name="glue_2_sketch", sheetSize=200)
sketch_2.rectangle(point1=(0.0, 0.0), point2=(glue_size_x, glue_size_y))

part_2 = model.Part(name="glue_2", dimensionality=THREE_D, type=DEFORMABLE_BODY)
part_2.BaseSolidExtrude(sketch=sketch_2, depth=glue_size_z)

#------------------------------------------------------------------------------
# Parts 3 : Bracket
# -----------------------------------------------------------------------------

sketch_3 = model.ConstrainedSketch(name="bracket_3_sketch", sheetSize=200)
sketch_3.rectangle(point1=(0.0, 0.0), point2=(
    2 * cover_size_x + gap, cover_size_y
))

part_3 = model.Part(name="bracket_3", dimensionality=THREE_D, type=DEFORMABLE_BODY)
part_3.BaseSolidExtrude(sketch=sketch_3, depth=bracket_size_z)

#------------------------------------------------------------------------------
# Parts 4 : Panel
# -----------------------------------------------------------------------------

sketch_4 = model.ConstrainedSketch(name="panel_4_sketch", sheetSize=200)
sketch_4.rectangle(point1=(0.0, 0.0), point2=(
    2 * cover_size_x + gap, cover_size_y
))

part_4 = model.Part(name="panel_4", dimensionality=THREE_D, type=DEFORMABLE_BODY)
part_4.BaseSolidExtrude(sketch=sketch_3, depth=panel_size_z)

#------------------------------------------------------------------------------
# Assembly: place both covers with the desized gap
# -----------------------------------------------------------------------------

asm = model.rootAssembly
asm.DatumCsysByDefault(CARTESIAN)

inst_1 = asm.Instance(name="cover_1-1", part=part_1, dependent=ON)
inst_2 = asm.Instance(name="cover_1-2", part=part_1, dependent=ON)
inst_3 = asm.Instance(name="glue_2-1", part=part_2, dependent=ON)
inst_4 = asm.Instance(name="glue_2-2", part=part_2, dependent=ON)
inst_5 = asm.Instance(name="glue_2-3", part=part_2, dependent=ON)
inst_6 = asm.Instance(name="glue_2-4", part=part_2, dependent=ON)
inst_7 = asm.Instance(name="bracket_3-1", part=part_3, dependent=ON)
inst_8 = asm.Instance(name="panel_4-1", part=part_4, dependent=ON)


# Shift cover-2 along X so that its face at local x=0 langs at global
# x = cover_size_x + gap.
asm.translate(
    instanceList=("cover_1-2",), vector=(cover_size_x + gap, 0.0, 0.0)
)

# Shift the glue
asm.translate(
    instanceList=("glue_2-1",),
    vector=(
        (cover_size_x - glue_size_x) / 2,
        cover_size_y / 2 - glue_size_y - glue_center_offset,
        cover_size_z
    )
)
asm.translate(
    instanceList=("glue_2-2",),
    vector=(
        (cover_size_x - glue_size_x) / 2,
        cover_size_y / 2 + glue_center_offset,
        cover_size_z
    )
)

asm.translate(
    instanceList=("glue_2-3",),
    vector=(
        cover_size_x + gap + (cover_size_x - glue_size_x) / 2,
        cover_size_y / 2 - glue_size_y - glue_center_offset,
        cover_size_z
    )
)
asm.translate(
    instanceList=("glue_2-4",),
    vector=(
        cover_size_x + gap + (cover_size_x - glue_size_x) / 2,
        cover_size_y / 2 + glue_center_offset,
        cover_size_z
    )
)

# Shift the bracket
asm.translate(
    instanceList=("bracket_3-1",),
    vector=(0.0, 0.0, cover_size_z + glue_size_z)
)

# Shift the panel
asm.translate(
    instanceList=("panel_4-1",),
    vector=(0.0, 0.0, cover_size_z + glue_size_z + bracket_size_z)
)

#------------------------------------------------------------------------------
# Reference point centered between the two facing cover surfaces
# -----------------------------------------------------------------------------

mid_x = cover_size_x + gap / 2.0
mid_y = cover_size_y / 2.0
mid_z = cover_size_z / 2.0

rp = asm.ReferencePoint(point=(mid_x, mid_y, mid_z))
