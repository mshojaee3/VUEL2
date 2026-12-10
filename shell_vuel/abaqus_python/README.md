# Abaqus Python modules

Shared modules for scripts that run inside Abaqus (`simulations/*/run.py` in
CAE, or `abq2019 python <module>.py`). Python 3 tooling that runs through `uv`
belongs in `tools/`.

Every module here must run under the Python that ships with Abaqus:

- Python 2.7 (Abaqus up to 2023) as well as Python 3 (Abaqus 2024 and later):
  `from __future__ import print_function`, no f-strings, type hints or
  `pathlib`.
- Only the standard library, the Abaqus modules (`odbAccess`,
  `abaqusConstants`, ...) and the bundled numpy, which is 1.6 in Abaqus 2019
  (no `ndarray.tobytes`, for example). Nothing can be installed with pip.

Scripts use a module by putting this folder on `sys.path`, as `run.py` does:

```python
ABAQUS_PYTHON_DIR = os.path.normpath(
    os.path.join(os.getcwd(), '..', '..', 'abaqus_python'))
sys.path.insert(0, ABAQUS_PYTHON_DIR)
import odb_to_vtu
```

| Module               | Purpose                                                    |
| -------------------- | ---------------------------------------------------------- |
| `odb_to_vtu.py`      | ODB to a VTK time series (`<job>.pvd` + `<job>_vtu/*.vtu`) |
| `join_state.py`      | VU1 state files of all MPI ranks to one `<job>_state.csv`  |
| `odb_hist_to_csv.py` | ODB history outputs to one `<job>_history.csv`             |
