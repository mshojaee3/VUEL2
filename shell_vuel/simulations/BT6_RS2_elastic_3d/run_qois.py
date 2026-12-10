# -*- coding: utf-8 -*-
"""Add element QoI histories using XY bounding boxes.
Run: just abq-cae noGUI=run_qois.py
"""
from __future__ import print_function
from abaqus import mdb
from abaqusConstants import DEFAULT, DOMAIN, OFF

INPUT_FILE = 'BT6_RS2_elastic_3d.inp'
JOB_NAME = 'BT6_RS2_elastic_3d_qoi'
INSTANCE_NAME = 'PART-1-1'
HISTORY_FREQUENCY = 10
TOLERANCE = 1e-8
NUM_CPUS = 8
NUM_DOMAINS = 8  # must be a multiple of NUM_CPUS

POINTS = (
    ('MIDDLE', 0.1, 0.1),
    ('LEFT', -17.6, 0.1),
    ('RIGHT-SUPPORT', 17.6, 5.6),
    ('RIGHT-EXTREME', 30.1, 0.1),
    ('BOTTOM', 0.1, -36.6),
    ('GLUE', 0.35, 21.35),
)
SOLID_LAYERS = (
    'POLED_IJKL_BRACKET2@1391_R2',
    'POLED_PANEL_TFE@1326_R',
    'POLED_PANEL_TOE@1324_R',
    'POLED_POL@1202_I',
    'POLED_POL_PSA@1208_R',
)
MEMBRANE_LAYERS = (
    'COATING_I',
    'COATING_J',
    'COATING_K',
    'COATING_L',
    'COATING_M',
)
SOLID_HISTORY = ('SP1', 'SP2', 'SP3')
MEMBRANE_HISTORY = ('LEP',)

def main():
    print('Importing input file...')
    model = mdb.ModelFromInputFile(name=JOB_NAME, inputFileName=INPUT_FILE)
    assembly = model.rootAssembly
    instance = assembly.instances[INSTANCE_NAME]
    step = next(name for name in model.steps.keys() if name != 'Initial')

    # NEW: read node coordinates once, avoiding repeated CAE node access.
    print('Caching XY node coordinates...')
    node_xy = [tuple(node.coordinates[:2]) for node in instance.nodes]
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

            print('Selecting elements in %s...' % layer)
            matches = [[] for point in POINTS]

            for element in source.elements:
                # NEW: calculate the XY bounding box instead of a convex outline.
                coordinates = [node_xy[i] for i in element.connectivity]
                if not coordinates:
                    continue
                xmin = min(point[0] for point in coordinates)
                xmax = max(point[0] for point in coordinates)
                ymin = min(point[1] for point in coordinates)
                ymax = max(point[1] for point in coordinates)

                # Z is unrestricted, so elements stacked in Z are all accepted.
                for i, (_, x, y) in enumerate(POINTS):
                    if (xmin - TOLERANCE <= x <= xmax + TOLERANCE and
                            ymin - TOLERANCE <= y <= ymax + TOLERANCE):
                        matches[i].append(element.label)

            for (position, x, y), labels in zip(POINTS, matches):
                name = (position + '_' + layer).replace('@', '_')
                if not labels:
                    print('Skipped %s at (%g, %g): no matching elements.'
                          % (name, x, y))
                    continue
                region = assembly.Set(
                    name=name,
                    elements=instance.elements.sequenceFromLabels(labels=tuple(labels)),
                )
                model.HistoryOutputRequest(
                    name='QoI-H-%03d' % (created + 1),
                    createStepName=step,
                    region=region,
                    variables=variables,
                    frequency=HISTORY_FREQUENCY,
                )
                created += 1
                print('%s: elements %s'
                      % (name, ', '.join(str(label) for label in labels)))

    print('Writing input file...')
    job = mdb.Job(
        name=JOB_NAME,
        model=model.name,
        parallelizationMethodExplicit=DOMAIN,
        multiprocessingMode=DEFAULT,
        numDomains=NUM_DOMAINS,
        numCpus=NUM_CPUS,
    )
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