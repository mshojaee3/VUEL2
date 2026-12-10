# shell4 VUEL: efficiency backlog

What is known and what is left for making the VUEL faster: `src/subroutine/shell4_vuel.f90`
(wrapper), `src/element/shell4_core.fypp` (element) and the material call they make. Item
numbers are stable, because other docs refer to them. Completed items and their measurements
are in `git show fc16c88:shell_vuel/docs/shell4-vuel-efficiency.md`.

## Where the time goes
`just bench-abaqus simulations/SemiCyl/latest/materials.json single`, at `5ac0ff0`: net
8 → 32 → 32 → 1, one P-core of an i7-13700K.

| | µs per call |
|---|---|
| net value | 0.20 |
| net gradient, `dual1_n8` | 0.47 |
| `material%response` | 0.51 |
| element call, linear (slot 1) | 0.46 |
| element call, PANN (slot 2) | 3.00 |

The 20x20 SemiCyl job has 400 elements and about 958,000 increments on 4 domains.

| | job wall time | VUEL, from the element call |
|---|---|---|
| slot 1 | 72.5 s | about 44 s |
| slot 2 | 330 s | about 290 s |

- **Run time scales with the increment count**, which may be about 8 times higher than
  stability needs (item 15).
- **On the PANN, the material is the cost:** 5 × `response` is about 2.5 of the 3.0 µs. The
  rest costs about what the whole linear call does. Element-side work cannot change slot 2
  much, so the next step there is the batched material call (see "Not low-hanging").
- `response` is one forward and one backward sweep of the net, plus little else. That is
  close to the floor for one material point at a time. The Hessian (5.6 µs) only runs at load
  time, for `c0`.
- On slot 1, about 40% of the wall time is outside the VUEL, which bounds any element gain.
- Parts of the element call, measured one at a time on the default compile line: rotation
  update 0.05–0.08 µs, drilling stiffness 0.08 µs, `rotary_scale` 0.02–0.03 µs. β damping
  adds 0.13 µs when on (`DAMP_BETA = 2e-5`); it is off, with `DAMP_BETA = 0`.
- SemiCyl runs in single precision. Double takes 18% (slot 1) and 26% (slot 2) more wall time
  and changes `U2` by at most 0.0003 (default compile line).

## Findings to keep
- **Measure the Abaqus build, not fpm.** Abaqus compiles one `amalgamated.for`, so ifort
  inlines across modules there, with other materials and precision. The stored transpose
  below measured 35% faster under fpm and made the SemiCyl run 20% slower until the next
  finding fixed it.
- **`!DIR$ ATTRIBUTES NOINLINE` on `affine_r` and `linmap_r` stays.** Inlined into the layer
  code, the matvec ran about 2.5 times slower. Without the directive, slot 2 is 25–40% slower
  under every flag set tried.
- **`linear_t` stores `wt = transpose(w)` and `backward` applies it with `linmap`.** A
  `dot_product` per column is a reduction that `/fp:precise` keeps sequential and
  unvectorized. It ran 2.8 times slower than `W x` on 128×128, and partial sums in the source
  did not close the gap. Avoid reductions in hot kernels for the same reason.
- **Net derivatives use the rule in `mlp_t%forward`** (`value_and_jacobian` one level down),
  not dual numbers pushed through every layer: about 2 plain evaluations against about 9 for
  the gradient.
- **Small differences on slot 2 can be code layout.** It moved by about 0.17 µs when routines
  that are never called were removed. Alternate the builds over at least three runs, and do
  not read less than that as a gain.
- `!DIR$ ATTRIBUTES FORCEINLINE` on `covariant_basis` and `to_local` gained nothing.
- Keep explicit sparse arithmetic on hot paths, such as `c0_times` for the linear material,
  rather than `matmul` over mostly zero matrices.
- Through `associate` names, ifort checks contiguity at every call that passes them
  (`for_contig_array`), so `shell4_force` uses `work%name`.

## Open
Ordered by what they could buy.

### 15. The stable increment may be about 8 times smaller than it needs to be
- The largest possible gain here, and untested: no job has run with a larger step.
- `vuel` sets `dtimeStable = CWAVE_SAFETY*char_len/c_wave`, with `CWAVE_SAFETY = 0.10`,
  `char_len = sqrt(area)` and one wave speed per material.
- Evidence (default compile line):
  - At 40x40, slot 1 took 591 s against 19 s for S4R, with a stable increment of 5.2e-5 against
    4.4e-4, so S4R's is 8.5 times larger. That leaves a factor of about 3.6 per increment.
  - An eigenvalue check of one undamped SemiCyl element put the stable step at 8.1× the current
    `dtimeStable` (`director-formulation.md`, decision 3).
- What the estimate leaves out:
  - the rotational limit `dt_rot ≈ sqrt(ρt³/(3·c0(7,7)))`, which `dtimeStable` ignores and which
    matters as `t/L` falls: about 2.1e-4 for that element;
  - the reduction by β damping, which is off with `DAMP_BETA = 0`;
  - a whole deforming mesh, and the PANN's stiffness as it departs from `c0`.
- **To do:** raise `CWAVE_SAFETY` in steps on SemiCyl, on both slots, and find where the run stops
  being stable. Then add what the limit needs, such as `dt_rot`, so that it holds on other
  models too. Results change with the step, so compare `U2` and the energy balance against the
  current runs and against S4R; byte comparison does not apply.

### 14. Abaqus's `/Qinit=snan /Qinit=arrays` fill every local array on every call
- With `/Qauto`, every local array is automatic, so on Abaqus's default compile line each call
  starts with `for_array_initialize` on all of them.
- `simulations/SemiCyl/latest/abaqus_v6.env` filters these two flags, `/Qfp-stack-check` and
  `/QaxAVX` out of `compile_fortran`. `just bench-abaqus` times that line
  (`ABAQUS_JOB_FFLAGS`). `FPM_FFLAGS` keeps all four, so `just test` still runs with the SNaN
  fill, and it is the only check left for uninitialized reads. SemiCyl, 20x20, single
  precision, jobs pinned to four P-cores, at `7b7345b`:

  | | default line | filtered |
  |---|---|---|
  | `material%response` | 0.73 µs | 0.50 µs |
  | element call, linear | 0.54 µs | 0.46 µs |
  | element call, PANN | 4.30 µs | 3.02 µs |
  | job, slot 1 | 88 s | 72.5 s |
  | job, slot 2 | 476 s | 330 s |

  History and state output of both jobs and `vuel_dump` are byte-identical. Slot 1 averages
  three default and two filtered jobs; slot 2 is one job each.
- Flags on top of the filter: `/QxCORE-AVX2 /O3` gain nothing at job level (74.5 s, 336 s).
  Adding `/Qfma` gives 63 s and 333 s but changes results, with `U2` within 3.4e-6 of its peak.
  `/fp:fast` variants gain little or nothing on slot 2. Keep `/Qauto`, `/recursive` and
  `/reentrancy:threaded`.
- With the filter, no more local arrays need moving out of hot routines.
- `shell4_work_t` stays. Under the filter, removing it changes neither results nor timing
  (0.45 / 3.04 µs, 73 s / 329 s); under the default line it costs slot 1 about 48%
  (0.80 µs against 0.54 µs).
- **Still to do:** add the filter to any other case that runs the VUEL.

### 3. Recomputing invariant data every increment (optional, larger)
- `shell4_force` rebuilds `frame_ref` (9 values), `dNdx` (40), `detJ` (5), `char_len` (1) and
  `m_trans`, `m_rot` (2) every increment, though they depend only on `coords`. VUEL has no
  per-element storage besides `svars`, so caching them costs 57 values per element, a larger
  `VARIABLES=` and a validity rule: fill them on the first increment, or when a sentinel is
  zero. `dx_ref_glob` (12) and `tan_ref` (6 per point) are also invariant.
- It can only save part of the 0.46 µs linear call, and nothing measurable on the PANN. The
  gain is not measured. Low priority unless linear runs become the bottleneck.

### 10. The internal energy is `½ ε·σ`, so `response` will gain an output
- This is a correctness fix for `ALLIE` on the PANN, not a speedup. It is here because it
  changes the `response` interface: do it before the batched material call (A6), so that
  `response_batch` is designed once.
- `corelem` sums `½ ε·σ`, which is the stored energy only for the linear material. Let
  `response` also return the energy density: the PANN's potential is the value its gradient
  pass already computes, and the linear material returns `½ ε·c0·ε`, written out sparse.
  `ip_state_update` passes it through. This changes the energy output for the PANN only.

## Not low-hanging
- **Batching over `kblock`.** Since every derivative of the net comes from
  `value_and_jacobian` on reals, batching the integration points turns both sweeps into real
  matrix-matrix products (GEMM), with no dual types involved. This can be done with the
  element kept scalar. Vectorizing the element itself only touches slot 1 and the element part
  of slot 2.
- The plan is Part A of `shell4-vuel-vectorization.md`, with the order in A9. It predates the
  director element, so its names and A0 numbers are out of date, and its passes need rewriting
  for `corelem`; the table above supports its conclusion. Results will not be byte-identical
  (A8).
- The job line compiles for `/QxSSE3`, which is 128-bit. Test wider instruction sets again
  once there are batched kernels: they gain nothing on today's scalar code.

## Verification for any of the above
- **Tests:** `just clean && just build && just test`. The clean step matters whenever a module
  interface changes, because of stale fpm objects.
- **Timing:** `just bench-abaqus simulations/SemiCyl/latest/materials.json single`, against a
  HEAD build, alternating. `just example bench_pann` and `just example time_vuel` time the fpm
  build, which does not decide anything.
- **Baseline for HEAD:** use a git worktree, after copying `build/dependencies/test-drive`
  into it, because fpm cannot fetch it there. Or `git stash push -- <changed files>`, then
  `just clean`.
- **Element output:** the unit tests call `shell4_force`, not `vuel`, and do not compare exact
  output. So compare `vuel` before and after with `just example vuel_dump`. It runs fixed curved
  quads with a large rigid rotation, for both slots, and writes `vuel_dump.txt`.
  - Layout per slot: the mass header and 2880 `amass` lines, then per increment a header, 120
    `rhs`, 60 `energy`, 5 `dtimeStable` and 580 `svars` lines. So a first difference at line
    7296 is slot 2's `rhs`.
- **Whole job:** jobs are deterministic, so repeated runs give byte-identical
  `<job>_state_r*.csv` and `<job>_history.csv`, and any difference is real. Run in a scratch
  directory, since a job overwrites its outputs:
  - Copy `<job>.inp`, `amalgamated.for` and `abaqus_v6.env` there.
  - Run `abq2019 job=<job> user=amalgamated.for cpus=4 domains=4 parallel=domain mp_mode=mpi
    interactive ask_delete=off`, from a process with affinity mask `0x154` (four P-cores).
  - Read the wall time from `<job>.sta` (1 s resolution). `abaqus_python/odb_hist_to_csv.py`
    writes the history CSV; `run.py` adds a `SumRF2` column to it, so compare shared columns
    against output from `run.py`.
