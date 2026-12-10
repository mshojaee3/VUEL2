# -*- coding: utf-8 -*-
"""Convert an ODB to a VTK time series: one .vtu per frame plus a .pvd index.

Runs under Abaqus Python, the only interpreter that can import odbAccess
(Python 2.7 up to Abaqus 2023). simulations/*/run.py imports it and calls
main() once the job has finished; for any other ODB run it standalone:

    abq2019 python abaqus_python/odb_to_vtu.py <job.odb>

Writes <job>.pvd next to the ODB and the frames to <job>_vtu/. Open the .pvd
in ParaView, or in notebooks/odb_displacement.ipynb. Use the Abaqus version
that wrote the ODB: a newer one refuses to open it read-only without
upgrading it first.

Every frame holds the undeformed shell mesh and all nodal field outputs of
that frame (U, V, A, RF, ...) as point data; nodes without a value are NaN.
Element outputs are not exported.

VU1 user elements reach the ODB as 1-node RNODE3D placeholders, so their
connectivity is taken from the job's input file (<job>.inp next to the ODB)
whenever the ODB itself holds no 3- or 4-node elements. That fallback
supports a single instance without a translation/rotation, which is what
simulations/*/run.py produces.

The VTK XML is written by hand: Abaqus Python has no VTK library, and its
numpy (1.6 in Abaqus 2019) predates ndarray.tobytes().
"""
from __future__ import print_function

import base64
import glob
import os
import sys

import numpy as np
from abaqusConstants import NODAL
from odbAccess import openOdb

VTK_CELL_TYPES = {3: 5, 4: 9}  # nodes per element -> VTK_TRIANGLE, VTK_QUAD
VTK_DTYPES = {'float32': 'Float32', 'float64': 'Float64',
              'int32': 'Int32', 'int64': 'Int64', 'uint8': 'UInt8'}


# =============================================================================
# Mesh
# =============================================================================

def odb_shells(odb):
    """(instance, label, connectivity labels) of the 3- and 4-node elements."""
    shells = []
    for inst_name, inst in odb.rootAssembly.instances.items():
        for elem in inst.elements:
            if len(elem.connectivity) in VTK_CELL_TYPES:
                shells.append((inst_name, elem.label, list(elem.connectivity)))
    return shells


def inp_shells(inp_path, inst_name):
    """Same as odb_shells, read from the *Element blocks of the input file."""
    shells = []
    in_element = False
    with open(inp_path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('**'):
                continue
            if line.startswith('*'):
                in_element = line.lower().startswith('*element,')
                continue
            if in_element:
                ints = [int(v) for v in line.rstrip(',').split(',')]
                if len(ints) - 1 in VTK_CELL_TYPES:
                    shells.append((inst_name, ints[0], ints[1:]))
    return shells


def read_mesh(odb, odb_path):
    """Nodes of every instance and the shell elements connecting them."""
    node_keys, coords = [], []
    for inst_name, inst in odb.rootAssembly.instances.items():
        for node in inst.nodes:
            node_keys.append((inst_name, node.label))
            coords.append(node.coordinates)
    index = dict((key, k) for k, key in enumerate(node_keys))

    shells = odb_shells(odb)
    if not shells:
        inp_path = os.path.splitext(odb_path)[0] + '.inp'
        inst_names = list(odb.rootAssembly.instances.keys())
        if len(inst_names) != 1:
            raise RuntimeError('no shell elements in the ODB and %d instances:'
                               ' the input-file fallback needs exactly one'
                               % len(inst_names))
        if not os.path.isfile(inp_path):
            raise RuntimeError('no shell elements in the ODB and no input file'
                               ' to read them from: %s' % inp_path)
        print('No shell elements in the ODB, reading them from %s' % inp_path)
        shells = inp_shells(inp_path, inst_names[0])

    conn = [index[(inst_name, n)] for inst_name, _, nodes in shells
            for n in nodes]
    sizes = [len(nodes) for _, _, nodes in shells]
    return {
        'index': index,
        'points': np.array(coords, dtype=np.float64),
        'node_labels': np.array([l for _, l in node_keys], dtype=np.int32),
        'elem_labels': np.array([s[1] for s in shells], dtype=np.int32),
        'connectivity': np.array(conn, dtype=np.int32),
        'offsets': np.cumsum(sizes).astype(np.int32),
        'types': np.array([VTK_CELL_TYPES[n] for n in sizes], dtype=np.uint8),
    }


def nodal_fields(frame, index):
    """{name: (n, ncomp) array} of the nodal field outputs of `frame`."""
    fields = {}
    for name, fo in frame.fieldOutputs.items():
        if not fo.locations or fo.locations[0].position != NODAL:
            continue
        ncomp = max(len(fo.componentLabels), 1)
        values = np.empty((len(index), ncomp), dtype=np.float32)
        values.fill(np.nan)
        for block in fo.bulkDataBlocks:
            rows = [index[(block.instance.name, l)] for l in block.nodeLabels]
            values[rows, :] = np.asarray(block.data).reshape(len(rows), ncomp)
        fields[name] = values
    return fields


# =============================================================================
# VTK XML
# =============================================================================

def data_array(name, array, ncomp=1):
    """Inline base64 <DataArray>: UInt64 byte count, then the raw data."""
    array = np.ascontiguousarray(array)
    raw = np.array([array.nbytes], dtype='<u8').tostring() + array.tostring()
    return ('<DataArray type="%s" Name="%s" NumberOfComponents="%d" '
            'format="binary">%s</DataArray>\n'
            % (VTK_DTYPES[array.dtype.name], name, ncomp,
               base64.b64encode(raw).decode('ascii')))


def write_vtu(path, mesh, fields):
    npts, ncells = len(mesh['points']), len(mesh['types'])
    with open(path, 'w') as f:
        f.write('<?xml version="1.0"?>\n'
                '<VTKFile type="UnstructuredGrid" version="1.0" '
                'byte_order="LittleEndian" header_type="UInt64">\n'
                '<UnstructuredGrid>\n'
                '<Piece NumberOfPoints="%d" NumberOfCells="%d">\n'
                % (npts, ncells))
        f.write('<Points>\n')
        f.write(data_array('Points', mesh['points'], 3))
        f.write('</Points>\n<Cells>\n')
        f.write(data_array('connectivity', mesh['connectivity']))
        f.write(data_array('offsets', mesh['offsets']))
        f.write(data_array('types', mesh['types']))
        f.write('</Cells>\n<PointData>\n')
        f.write(data_array('node_label', mesh['node_labels']))
        for name in sorted(fields):
            f.write(data_array(name, fields[name], fields[name].shape[1]))
        f.write('</PointData>\n<CellData>\n')
        f.write(data_array('element_label', mesh['elem_labels']))
        f.write('</CellData>\n</Piece>\n</UnstructuredGrid>\n</VTKFile>\n')


def write_pvd(path, entries):
    """`entries`: (total time, frame file relative to the .pvd)."""
    with open(path, 'w') as f:
        f.write('<?xml version="1.0"?>\n'
                '<VTKFile type="Collection" version="1.0">\n<Collection>\n')
        for time, file_name in entries:
            f.write('<DataSet timestep="%.9g" part="0" file="%s"/>\n'
                    % (time, file_name))
        f.write('</Collection>\n</VTKFile>\n')


# =============================================================================
# Driver
# =============================================================================

def main(odb_path):
    odb_path = os.path.abspath(odb_path)
    job = os.path.splitext(os.path.basename(odb_path))[0]
    pvd_path = os.path.splitext(odb_path)[0] + '.pvd'
    vtu_dir = os.path.splitext(odb_path)[0] + '_vtu'
    if not os.path.isdir(vtu_dir):
        os.makedirs(vtu_dir)
    for old in glob.glob(os.path.join(vtu_dir, '*.vtu')):
        os.remove(old)

    odb = openOdb(path=odb_path, readOnly=True)
    try:
        mesh = read_mesh(odb, odb_path)
        entries = []
        for step in odb.steps.values():
            for frame in step.frames:
                file_name = '%s_%04d.vtu' % (job, len(entries))
                write_vtu(os.path.join(vtu_dir, file_name), mesh,
                          nodal_fields(frame, mesh['index']))
                entries.append((step.totalTime + frame.frameValue,
                                os.path.basename(vtu_dir) + '/' + file_name))
    finally:
        odb.close()

    write_pvd(pvd_path, entries)
    print('Wrote %s: %d nodes, %d elements, %d frames'
          % (pvd_path, len(mesh['points']), len(mesh['types']), len(entries)))


if __name__ == '__main__':
    if len(sys.argv) != 2:
        raise SystemExit('usage: abaqus python odb_to_vtu.py <job.odb>')
    main(sys.argv[1])
