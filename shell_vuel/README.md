# Shell Abaqus User Element
An Abaqus/Explicit VUEL shell element with support for physics-augmented
neural network (PANN) constitutive models.

## Setup (Windows)

Install [Intel oneAPI](https://www.intel.com/content/www/us/en/developer/tools/oneapi/fortran-compiler.html) (`ifort`, default path, VS2022),
[fpm](https://fpm.fortran-lang.org), [just](https://just.systems) and
[uv](https://docs.astral.sh/uv/). The recipes load oneAPI and install the
Python tools (fypp) themselves. The Abaqus include path in the justfile
assumes `C:/SIMULIA/CAE/2019`; change `ABAQUS_JOB_FFLAGS` if yours differs.

```cmd
just -l           :: list all recipes
just build        :: build the Fortran sources
just test         :: run all unit tests
just amalgamate   :: write dist/amalgamated.for, the file Abaqus compiles
just clean        :: remove build artifacts
```

Pass `user=dist\amalgamated.for` to Abaqus. A simulation directory writes
its own `amalgamated.for` instead (see [Simulation](#simulation)).

## Simulation

A simulation directory (see `simulations/SemiCyl/latest/`) needs:

- `justfile`: forwards to the root justfile. Set `SHELL_VUEL_DIR` at its top
  to the path of `shell_vuel/`.
- `abaqus_v6.env`: adds `abaqus_python/` to the Abaqus Python path.
- `materials.json`: assigns each material slot a kind and a parameter file,
  e.g. `{ "slot": 1, "kind": 1, "file": "vuel_material_kind_1.json" }`.
- The material files listed in `materials.json`.
- A CAE script (e.g. `run.py`) that builds and submits the job.

From that directory:

```cmd
just amalgamate             :: write ./amalgamated.for with these materials
just abq-cae script=run.py  :: amalgamate, then run the script in Abaqus/CAE
```

## Development

- Sources under `src/` are `.fypp` templates expanded into `src/_generated/`
  on every build. Don't edit the generated files.
- Run a single test suite or test with `just test material_linear` or
  `just test material_linear response-general`. Each suite is
  `test/test_<module>.f90`, registered in `test/check.f90`.
