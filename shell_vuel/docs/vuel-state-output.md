# VU1 state output through VEXTERNALDB

The element state of the VU1 user element (`svars`: section strains, section forces
and material state at the integration points) is written during an Abaqus/Explicit
run at the field-output increments, and joined after the run into one CSV table per
job, `<job>_state.csv`, next to the ODB.

## Usage

In `simulations/*/run.py`:

```python
# VU1 only: evenly spaced intervals per step at which the user element state is
# written (jprops(2), see docs/vuel-state-output.md). Also the number of ODB
# field-output intervals, so the two land on the same increments. 0 = off, and
# the field output keeps the Abaqus default.
N_STATE_INTERVALS = 20
```

`run.py` passes it to the element as `jprops(2)` and sets the same number of intervals
on the ODB field output. After the job, it calls `join_state.main(ODB)`, which writes
`<job>_state.csv`. For a job run some other way:

```
abq2019 python abaqus_python/join_state.py <job.odb>
```

Then read the table with any CSV reader, e.g. polars:

```python
import polars as pl
df = pl.read_csv("SemiCyl_VU1_slot1_state.csv")
```

Rows belong to ODB frames by `kStep` and `kInc` (the frame's step and
`incrementNumber`), not by time: the total time accumulates single-precision rounding
(0.20000076 at the end of two steps of 0.1 in a one-element probe).

## Why not through the ODB

Abaqus/Explicit writes no element output for user elements. The SemiCyl VU1 runs show
both dead ends:

- `*Element Output` (SDV, ESDV): the `.dat` file reports
  `***WARNING: THE *ELEMENT OUTPUT OPTION IS NOT SUPPORTED FOR USER ELEMENTS`.
  ESDV does not exist in Explicit at all, not even for S4R.
- `*File Output` + `*El File ... SDV`: the `.fil` (and its ASCII copy `.fin`) holds
  increment headers (record 2000) and energies (record 1999), but no element
  (record 1) or SDV (record 5) records.

VU1 elements reach the ODB only as 1-node placeholders, which is also why
`odb_to_vtu.py` takes their connectivity from the `.inp`.

So the VUEL hands its state to VEXTERNALDB, which writes it to a file of its own at the
output increments, and `abaqus_python/join_state.py` joins the files of all MPI ranks
after the run. The ODB stays the source of the mesh, the nodal fields and everything
that is not a VU1 element.

Alternatives considered and dropped:

- **An overlay of M3D4 elements on the VU1 nodes, filled by VUSDFLD.** The overlay is a
  built-in element on every VU1 element, every increment: roughly 0.3–1 µs each,
  against 0.5–0.7 µs for the linear VU1 element itself. It changes the model (1e-8
  stiffness and mass), needs seven feasibility checks (M3D4 in Explicit, VUSDFLD with
  no field variables, label numbering, point mapping, call order, `*Depvar` names, CAE
  writing the material), and may show the state of the previous increment, since the
  order of VUEL and VUSDFLD calls is not documented. Its shared module buffer also
  needs both elements of a pair in one process, which MPI does not guarantee. In
  return it would give contours in Abaqus/Viewer.
- **VEXTERNALDB writing complete VTU files.** Self-contained for a VU1-only model, but
  the VUEL gets no node labels, so every element would carry its own four nodes, and
  reactions, rigid bodies and other parts would be missing.

## What VEXTERNALDB guarantees

From the Abaqus 2016 documentation and from probe jobs on Abaqus 2019 (2026-10-14,
one to four C3D8R elements):

- It is called at the start of the analysis, at the start of each step, three times
  per increment (`SetupIncrement`, `StartIncrement`, `EndIncrement`), at the end of
  each step and at the end of the analysis. All other user subroutines of an
  increment run after its `StartIncrement` call and before its `EndIncrement` call.
- At `StartIncrement` the increment `dTime` is final, so `time + dTime` is the time
  `EndIncrement` will report. At `SetupIncrement` it is only proposed.
- `r_Array(4)` is the step period. The 2016 documentation lists three entries; 2019
  passes four.
- `i_Array` has 8 entries in 2019. `i_Array(7)` is 1 on every call; set to 0 at
  `SetupIncrement`, it stopped every further VEXTERNALDB call until the end of the
  step. It added no output frames. Entry 8 is a constant, 20170823. Neither is used.
- In thread mode it is called on every thread. Thread mode is refused at the start of
  the analysis, so every process has one thread: one VEXTERNALDB caller, and all VUEL
  calls of the process on the same thread. Every module variable below relies on
  that.

## Data flow

```
 run.py (CAE)
  └─ *UEL Property, elset=USERELS:  slot, N_STATE_INTERVALS      jprops(1:2)

 Abaqus/Explicit, every MPI process (one thread each)
  vexternaldb(StartAnalysis)  materials_init; restart = (total time > 0)
  vexternaldb(StartStep)      k_out = 0
  every increment
   vexternaldb(StartIncrement)  output_now = output_due(step time + dTime, ...)
                                first time: open <job>_state_r<rank>.csv
   vuel
    ├─ shell4_force → svars(kblock, :)
    └─ if (output_now) output_store(jElem, nstatev, svars(kblock, :))
   vexternaldb(EndIncrement)    if (output_now) output_write(kStep, kInc, times)
  vexternaldb(EndAnalysis)    close the file

 post-processing (run.py, Abaqus Python)
  <job>.odb ──► odb_to_vtu.py ──► .pvd + .vtu (nodal fields)
  <job>_state_r*.csv ──► join_state.py ──► <job>_state.csv ──► polars, pandas, ...
```

## Design

### Module `element_shell4_output`

`src/element/shell4_output.f90`. Per process, so plain module variables:

```fortran
  integer, save :: n_intervals = 0       ! per step; 0 = no state output
  logical, save :: output_now = .false.  ! this increment is an output increment
  integer, save :: k_out = 0             ! output intervals of this step already written
  integer, save :: unit_out = -1         ! open state file, -1 if none (newunit never gives -1)

  integer, save :: max_nstatev = 0       ! material columns of the file
  integer, save :: n_stored = 0          ! elements stored this increment
  integer, allocatable, save :: label_out(:), nstatev_out(:)
  real(wp), allocatable, save :: sv_out(:, :)   ! (nIP*(nSvarsCore + max_nstatev), element)
```

- `output_open(path, nstatev_max, restart, ok, msg)` opens the file of this process
  and sizes the buffer; `output_close` closes it. `nstatev_max` is
  `material_max_nstatev()`, the largest `nstatev` of the loaded materials.
- `output_store(label, nstatev, sv)` appends one element. An element with fewer state
  variables fills only its first columns; `nstatev_out` tells `output_write` how many
  material values each element has. The buffer doubles with `move_alloc` when it is
  full, which is safe because only this process's one thread calls it, and needs no
  assumption about element labels or about what `nTotalElements` counts per MPI
  process.
- `output_write(kstep, kinc, total_time, step_time)` writes the rows of one output
  increment, flushes the file, so a run that stops later keeps them, and empties the
  buffer.
- `output_due` and `output_reached` are `pure` functions, so the schedule is
  unit-tested without Abaqus.

### Where the setting comes from

`N_STATE_INTERVALS` is `jprops(2)` of the element, next to the material slot in
`jprops(1)` (`kStateIntervals` and `kMatSlot` in `element_shell4_core`). 0, or a
missing `jprops(2)`, switches the output off.

- VEXTERNALDB gets no element properties, so the VUEL copies it to `n_intervals` on
  every call. The first `StartIncrement` with a known `n_intervals` is that of
  increment 2. The first output time, `period/N`, is many increments later, so
  nothing is missed.
- A process whose domain has no VU1 element never learns `n_intervals` and writes
  nothing.
- `run.py` sets the same number of intervals on the ODB field output, so both write
  at the same increments (see Schedule).

### Schedule

Abaqus/Explicit writes a field-output frame at the first increment that ends at or
after each interval time; the probes show it, e.g. frame 1 of 2 at increment 90,
t = 1.0027e-5 for an interval of 1e-5. VEXTERNALDB applies the same rule, in step
time, at `StartIncrement`:

```fortran
  pure logical function output_due(t_end, period, n_intervals, k_out)
    !! t_end: step time at the end of this increment (step time + dTime)
    real(wp), intent(in) :: t_end, period
    integer, intent(in) :: n_intervals, k_out
    real(wp) :: t_next

    output_due = .false.
    if (n_intervals <= 0 .or. k_out >= n_intervals) return
    t_next = period*real(k_out + 1, wp)/real(n_intervals, wp)
    if (k_out + 1 < n_intervals) then
      output_due = t_end >= t_next
    else
      output_due = t_end >= t_next - spacing(t_next)
    end if
  end function
```

- Abaqus compares without tolerance. In the SemiCyl runs (single precision,
  increment ≈ 1e-4, i.e. ~14 ulps of the step time) a step time 3 ulps short of 90,
  and one 1 ulp short of 65, got no frame; the frame came one increment later. Any
  tolerance on intermediate interval times writes rows one increment early: one of
  1e-6 of the period spans a whole increment there, and even one ulp misses the
  frame at 65.
- The last interval ends at the step end, where Abaqus sets the step time to the
  period exactly. One ulp there absorbs the rounding of `step time + dTime` against
  it.
- At `StartIncrement` VEXTERNALDB also takes `output_reached`, the number of interval
  times reached, from the same `t_end`, and sets `k_out` to it at `EndIncrement`. So
  an increment that spans two interval times counts both, and rounding cannot make an
  increment due without advancing `k_out`.
- The ODB also has a frame at increment 0 of each step. No VUEL call precedes it, so
  there are no rows for it: its state is zero in step 1, and the last output of the
  previous step otherwise.

### VEXTERNALDB

`src/subroutine/vexternaldb.f90`, after the thread-mode guard:

- `StartAnalysis`: after `materials_init`, notes whether the analysis continues from a
  restart point (total time > 0).
- `StartStep`: `k_out = 0`.
- `StartIncrement`: decides `output_now` as above. At the first output increment it
  opens the state file of this rank. If that fails, it warns once and writes no state
  output for the rest of the analysis; the analysis itself continues.
- `EndIncrement`: if `output_now`, writes the rows and advances `k_out`.
- `EndAnalysis`: closes the file.

If `r_Array` has fewer than four entries (no step period, as in the 2016
documentation), there is no state output.

### File format

CSV, chosen for being readable at all and easy to merge, not for speed or size. One
file per MPI process, `<job>_state_r<rank>.csv` in the job directory (`vgetoutdir`,
`vgetjobname`, `vgetrank`), one row per integration point:

```
kStep,kInc,total_time,step_time,elem,ip,eps1,…,eps8,sig1,…,sig8,sv1,…,svM
```

| Columns | Content |
|---|---|
| `kStep`, `kInc` | step and increment of the output increment |
| `total_time`, `step_time` | times at the end of the increment |
| `elem` | element label (`jElem`), the label of the `.inp` |
| `ip` | integration point, 1 … `nIP` |
| `eps1` … `eps8`, `sig1` … `sig8` | the core `svars` of the point, in stored order |
| `sv1` … `svM` | material state, `M = max_nstatev`; empty past the element's own `nstatev` |

Example with `max_nstatev = 2` (values shortened):

```csv
kStep,kInc,total_time,step_time,elem,ip,eps1,eps2,eps3,eps4,eps5,eps6,eps7,eps8,sig1,sig2,sig3,sig4,sig5,sig6,sig7,sig8,sv1,sv2
1,412,5.0000000000000003E-002,5.0000000000000003E-002,101,1,1.2345678901234567E-004,…,3.1415926535897931E+001,2.7182818284590451E+000
1,412,5.0000000000000003E-002,5.0000000000000003E-002,101,2,…
```

- The header row is the only non-data line, so the files read with default settings.
  A new analysis replaces an existing file and writes the header. An analysis that
  continues from a restart point (total time > 0 at `StartAnalysis`) appends to a
  non-empty existing file, without a second header.
- The file is opened at the first output increment, so a process without state
  output (no VU1 element, or `N_STATE_INTERVALS = 0`) writes no file.
- Reals use `ES24.16E3` in a double-precision run and `ES15.8E2` in a single-precision
  one: 17 and 9 significant digits, enough to read back the stored value exactly.
  Times always use `ES24.16E3`.
- Each value goes through a character buffer and `trim(adjustl(...))`, so fields have
  no leading blanks. NaN is written as `NaN`.
- The core columns are numbered, not named, as in `svars`. The point order is that of
  `corelem`: (ξ, η) = (−,−), (−,+), (+,−), (+,+), then the reduced shear point 5.
- All quantities refer to the Cartesian coordinates of the reference element frame
  (§17.3 of the element note), not to Abaqus's shell directions. Invariants are frame-free;
  components are not comparable one to one with S4R output.

### Joining: `join_state.py`

Every element belongs to exactly one process, so the rank files do not overlap and
concatenating them is the merge. After a restart, rows from beyond the restart point
of the earlier run are followed by new ones for the same increments; the last row per
`(kStep, kInc, elem, ip)` is the valid one.

`abaqus_python/join_state.py` follows the rules of that folder (Python 2.7 and 3,
standard library only). `main(path)` takes the ODB path or the job name, reads every
`<job>_state_r<rank>.csv` in numeric rank order with the `csv` module, keeps the last
row per `(kStep, kInc, elem, ip)`, and writes `<job>_state.csv` sorted by that key.
Values are copied as text, so no digit is lost. Rank files with different headers are
an error; without rank files it prints a note and returns `None`. The rank files are
left in place.

### Calls without VEXTERNALDB

The Explicit packager calls VUEL for the mass matrix without ever calling VEXTERNALDB
(see `material_get`), and so do the fpm drivers (`time_vuel`, `vuel_dump`,
`vuel_gradient`). `output_now` stays `.false.` there, so the VUEL never stores, and the
mass call does not reach the hook anyway.

### No `ieee_arithmetic`

Abaqus compiles the subroutine without `/libs:dll`, so its object asks for the static
runtime `libifcoremt`, while Abaqus links against `LIBIFCOREMD` first. The real(4)
`ieee_is_nan` exists only in the static runtime; using it pulled `libifcoremt` objects
into the link and failed it with duplicate `for_open`/`for_alloc_allocatable`
symbols. NaN is detected as `x /= x`, which `/fp:precise` keeps. The fpm build and
`bench-abaqus` link with `/libs:dll` and do not show the problem; only the Abaqus job
link does.

## Tests and checks

- **Unit tests**, `just test shell4_output` (`test/test_shell4_output.f90`):
  - `schedule`: output at the first increment at or after each interval time and at
    the step end, none with `n_intervals = 0`, and an increment past two interval
    times counts both.
  - `schedule-tolerance`: one ulp short of the period reaches the last interval,
    three ulps short do not; one ulp short of an intermediate interval time does not
    reach it.
  - `store-grows`: more elements than the initial capacity are all kept, in order.
  - `roundtrip`: two output increments of two elements with different `nstatev`,
    read back with list-directed reads: header, row count, labels, points, empty
    material columns, and values equal, not only close.
  - `nan`: a NaN value is written as `NaN`.
  - `material_registry`/`init-and-get` checks `material_max_nstatev`.
- **VUEL hook**: `vuel_dump` byte-identical with and without it; `bench-abaqus`
  unchanged (see Cost).
- **Probes** (Abaqus 2019): the four-element C3D8R model without VU1 elements runs in
  MPI mode and writes no state file; a one-element VU1 job (label 7, two steps,
  4 intervals) writes 40 rows, at the increments of the ODB frames, with `elem` = 7.
- **join_state.py**: Python 2.7 (Abaqus) and Python 3 write the same file; one rank
  file comes through unchanged; a later rank file wins on a repeated key, `r10` sorts
  after `r2`, and the output is sorted.
- **SemiCyl** (400 elements, 4 domains, slots 1 and 2): the `.inp` has
  `i properties=2` and `*UEL Property` `slot, 20`; the `.dat` has no element-output
  warning; every one of the 20 ODB frames has its 2,000 rows (400 elements × 5
  points), at the frame's increment and with its step time exactly; the element
  labels are those of the `.inp`.

## Cost

Measured 2026-10-14: SemiCyl, 400 elements, ~958,000 increments, single precision,
4 MPI domains, Abaqus 2019, one run per job, all four from the command line with the
same options as `run.py`'s job.

| Job | `N_STATE_INTERVALS = 0` | `N_STATE_INTERVALS = 20` | Difference |
|---|---|---|---|
| slot 1 (linear) | 92 s | 93 s | +1 s (+1.1 %) |
| slot 2 (PANN) | 485 s | 489 s | +4 s (+0.8 %) |

- The differences are single runs, so they bound the cost rather than measure it:
  at most about 1 % of the wall time. The test of `output_now` runs for every
  element and increment; `output_store` and `output_write` only at the 20 output
  increments.
- In the bench-abaqus build, the VUEL takes 0.64 µs (slot 1) and 4.34–4.39 µs
  (slot 2) per element, with or without the hook.
- File size: 3.1 MB per rank, 12.4 MB joined (40,000 rows of 22 fields, about 310 B
  per row).
- No change to the model, the stable time increment or the ODB: the increment counts
  are those of runs without state output.

## Open questions

- **Termination.** When Abaqus terminates an analysis (an error, or `iStatus` set to
  terminate), it runs one more increment of zero length to write the final field
  output. That increment does not satisfy `output_due`, so the final ODB frame has no
  rows. Proposal: treat `dTime == 0` at `StartIncrement` as an output increment. To be
  checked on a run that terminates, e.g. the SemiCyl slots that stopped with
  "Excessive rotation".
- **Restart.** Whether the total time at `StartAnalysis` of a continued (`recover`)
  analysis is that of the restart point, so the file is appended to, is untested.

## Possible extensions

- The state in ParaView: add it to the frames `odb_to_vtu.py` writes as CellData,
  matched by `kStep`/`kInc`, e.g. `eps`/`sig` averaged over the four in-plane points,
  `eps_shear`/`sig_shear` from the reduced point, and per-point copies. For a
  per-point display, split each quad into four sub-quads (corners, edge midpoints,
  centre), each carrying the values of its point.

## Sources

- VEXTERNALDB, Abaqus User Subroutines Reference Guide 1.2.4 (2016), and the probe
  jobs described under "What VEXTERNALDB guarantees".
- SIMULIA community, "Abaqus/Explicit VUEL: SVARS stored correctly but SDV not
  visible in ODB Visualization" (the same problem, unanswered).
  https://3dswym.3dexperience.3ds.com/question/simulia-community/abaqus-explicit-vuel-svars-stored-correctly-but-sdv-not-visible-in-odb-visualization_bC1UXxKETjOeBuIxIwlrug
- For the dropped overlay: NguyenLabJHU, Abaqus-UEL-Elasticity
  (https://github.com/NguyenLabJHU/Abaqus-UEL-Elasticity), and Msekh et al., Comput.
  Mater. Sci. 96 (2015) 472–484, doi:10.1016/j.commatsci.2014.05.071.
