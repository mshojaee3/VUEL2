# -*- coding: utf-8 -*-
"""Add element QoI histories and write an Abaqus input file.

Run from the model folder: abaqus cae noGUI=prepare_qois.py
"""
from __future__ import print_function

from abaqus import mdb
from abaqusConstants import OFF

INPUT_FILE = 'wp2_bt1_rs2_solid_dynamic.inp'  # Use your actual source filename.inp.
JOB_NAME = 'wp2_bt1_rs2_solid_dynamic_qoi'   # Writes JOB_NAME.inp.
INSTANCE_NAME = 'SPECIMEN-1'
HISTORY_FREQUENCY = 10       # Every 10 solver increments.

# Points choosen must be inside the element 
POINTS = (
    ('MIDDLE', 0.1, 0.1),
    ('POSITIVE_MIDDLE', 2.6, 0.1),
    ('POSITIVE_FAR', 4.1, 0.1),
    ('NEGATIVE_MIDDLE', -2.4, 0.1),
    ('NEGATIVE_FAR', -3.9, 0.1),
)

SOLID_LAYERS = ('PLY1', 'PLY2', 'PLY3', 'PLY4')
MEMBRANE_LAYERS = ('COAT_BOT', 'COAT_PLY12', 'COAT_PLY23',
                   'COAT_PLY34', 'COAT_TOP')
SOLID_HISTORY = ('SP1', 'SP2', 'SP3')
MEMBRANE_HISTORY = ('LEP',)


def cross(a, b, c): # function used to select the elements
    """Positive when c is to the left of the edge from a to b."""
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])


def xy_footprint(instance, element):
    """Return the counterclockwise convex outline of the projected nodes."""
    points = sorted(set(tuple(instance.nodes[i].coordinates[:2])
                        for i in element.connectivity)) # sorts the element from (x,y,z) to (x,y)
    lower, upper = [], []
    for side, ordered in ((lower, points), (upper, reversed(points))):
        for point in ordered:
            while len(side) >= 2 and cross(side[-2], side[-1], point) <= 0:
                side.pop()
            side.append(point)
    return lower[:-1] + upper[:-1]


def main():
    model = mdb.ModelFromInputFile(name=JOB_NAME, inputFileName=INPUT_FILE)
    assembly = model.rootAssembly
    instance = assembly.instances[INSTANCE_NAME]
    step = next(name for name in model.steps.keys() if name != 'Initial')
    print(list(assembly.sets.keys()))
    created = 0
    for layers, variables in ((SOLID_LAYERS, SOLID_HISTORY),
                              (MEMBRANE_LAYERS, MEMBRANE_HISTORY)):
        for layer in layers:
            if layer in instance.sets:
                source = instance.sets[layer]
            elif INSTANCE_NAME + '.' + layer in assembly.sets:
                source = assembly.sets[INSTANCE_NAME + '.' + layer]
            else:
                print('Skipped %s: layer set missing.' % layer)
                continue

            matches = [[] for point in POINTS]
            for element in source.elements:
                outline = xy_footprint(instance, element) # gets the ordered edges for the element
                if len(outline) < 3:
                    continue
                edges = list(zip(outline, outline[1:] + outline[:1]))
                for i, (_, x, y) in enumerate(POINTS):
                    if all(cross(a, b, (x, y)) >= 0 for a, b in edges):
                        matches[i].append(element.label)

            for (position, x, y), labels in zip(POINTS, matches):
                name = position + '_' + layer
                if len(labels) != 1: #skips the set if 2 elements match
                    print('Skipped %s at (%g, %g): %d matching elements.'
                          % (name, x, y, len(labels)))
                    continue
                region = assembly.Set(
                    name=name,
                    elements=instance.elements.sequenceFromLabels(labels=tuple(labels)),
                )
                model.HistoryOutputRequest(
                    name='H-' + name, createStepName=step, region=region,
                    variables=variables, frequency=HISTORY_FREQUENCY,
                )
                created += 1
                print('%s: element %d' % (name, labels[0]))

    job = mdb.Job(name=JOB_NAME, model=model.name)
    job.writeInput(consistencyChecking=OFF)
    print('Wrote %s.inp with %d of %d new QoI sets.' %
          (JOB_NAME, created, len(POINTS) * (len(SOLID_LAYERS) + len(MEMBRANE_LAYERS))))
    job.submit(consistencyChecking=OFF)
    job.waitForCompletion()

    import odb_hist_to_csv
    history_file = odb_hist_to_csv.main(JOB_NAME + '.odb')
    print('Saved history CSV: %s' % history_file)


if __name__ == '__main__':
    main()