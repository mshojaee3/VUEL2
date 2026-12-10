# shell4 VUEL: vectorizing over `kblock`, and the damping pass first

This note covers three related pieces of work:
- **Part A** says what vectorizing the element over `kblock` would mean for
  `src/subroutine/shell4_vuel.f90` and `src/element/shell4_core.fypp`, and which part
  of it pays. It is the "Not low-hanging" item of `shell4-vuel-efficiency.md`.
- **Part B** (done) records item 1 of that backlog: the Rayleigh-β damping pass now
  uses the initial section stiffness `c0` instead of a second `corelem` call. It came
  first, on its own merits and because it removed the hardest obstacle to Part A.
- **Part C** gives the element one memory layout, the one Abaqus passes, so the
  wrapper loses its DOF index arithmetic and its copies, and a later step to Part A
  only adds a leading chunk index. It replaces backlog item 9.

This note predates the director element (`director-formulation.md`). Names and code
excerpts such as `frame_curr`, `theta_rigid`, `corot_logvec`, `u_def_loc` and `f_loc`
belong to the corotational element and are gone, and so is the damping of Part B: the
Rayleigh-β damping now acts on the strain difference. The argument of Part A, that the
payoff is in the batched material call, was not measured again.

---

## Part A: vectorizing over `kblock`

### The idea
Abaqus passes the VUEL a block of up to `nblock` elements, with `kblock` as the
**first** index of every array: `u(nblock, ndofel)`, `coords(nblock, nnode, mcrd)`,
`svars(nblock, nsvars)`, `rhs(nblock, ndofel)`. Fortran is column-major, so
consecutive elements sit next to each other in memory.

The code runs `kblock` as the outermost loop and handles one element at a time. Every
`u(kblock, iu)` or `rhs(kblock, irx)` access therefore jumps `nblock` values. The
per-element arithmetic works on 2x2, 3x3 and 6x4 objects, which are too short for SIMD
lanes.

Vectorizing turns this around. Every element does exactly the same arithmetic, so
`kblock` becomes the **innermost**, contiguous index of every local quantity. Each
statement then runs over a chunk of elements at once: with AVX2, 4 doubles or 8
singles per instruction (SemiCyl runs in single precision).

### A0. Where the time goes, and what that means here
The profile this part asked for exists (see "Where the time goes" in
`shell4-vuel-efficiency.md`):
- **PANN, fpm build** (double, 128-wide net): about 27 µs per element call, of which
  5 × `response` ≈ 26 µs. The element arithmetic is a few percent.
- **PANN, Abaqus build** (SemiCyl, 8 → 32 → 32 → 1, single, one P-core): about
  4.3 µs per element call; the net's gradient alone is 5 × 0.65 ≈ 3.3 µs of it.
- **Linear:** about 0.6–0.7 µs per element call, all of it element arithmetic.

So the PANN is the case to speed up, and its time is in the net. SIMD across elements
in the wrapper and `corelem` (A1–A5) would only touch the linear slot and the
remaining 20–25% of the Abaqus-build PANN call. The payoff is the **batched material
call** (A6), which can be done with the element kept scalar (A9).

### A1. Every local gets a leading chunk dimension
The block is processed in chunks of `nb` elements (a `parameter`, 16 or 32), with a
remainder chunk at the end:

```fortran
integer, parameter :: nb = 32
real(wp) :: x_ref_glob(nb, nDimSpace, nNodes), x_curr_glob(nb, nDimSpace, nNodes)
real(wp) :: frame_ref(nb, 3, 3), frame_curr(nb, 3, 3)
real(wp) :: rot_rigid(nb, 3, 3), theta_rigid(nb, 3)
real(wp) :: x_ref_loc(nb, nDimSurf, nNodes), x_curr_loc(nb, nDimSpace, nNodes)
real(wp) :: dNdx(nb, nNodes, nDimSurf, nIP), detJ(nb, nIP)
real(wp) :: u_def_loc(nb, nDofNode, nNodes), f_loc(nb, nDofNode, nNodes)
logical  :: degenerate(nb)
```

At roughly 250 values (about 2 KB in double) per element, a chunk of 16–32 elements
stays in L1/L2. That is why the block is cut into chunks rather than processed whole.

### A2. Every operation becomes a loop with `k` innermost
For example, the back-transform:

```fortran
! now: one element, strided writes to rhs
rhs(kblock,iu) = f_loc(iu) * frame_curr(1, 1) + f_loc(iv) * frame_curr(1, 2) &
               + f_loc(iw) * frame_curr(1, 3)

! vectorized: contiguous in k for both the locals and rhs
do node = 1, nNodes
   do i = 1, 3
      iu = nDofNode*(node-1) + i
      !$omp simd
      do k = 1, n                      ! n = nb, or the remainder
         rhs(k0+k, iu) = frame_curr(k,i,1)*f_loc(k,1,node) &
                       + frame_curr(k,i,2)*f_loc(k,2,node) &
                       + frame_curr(k,i,3)*f_loc(k,3,node)
      end do
   end do
end do
```

Reads from `u`, `v` and `coords` and writes to `rhs` all become unit-stride slices
such as `u(k0+1:k0+n, iu)`.

### A3. Branches become masks
SIMD lanes cannot take different paths:

| Now | Vectorized |
|---|---|
| `if (degenerate) goto 800` (frames, `ref_geometry`) | carry `degenerate(nb)`, keep computing, zero `rhs` and `dtimeStable` for bad lanes at the end |
| `make_unit_vector` early `return` | divide by `max(s, tiny)`, set `degenerate(k) = s < 1e-14` |
| `inv_2d` with `detJ <= 0` | flag the lane, put a safe `detJ` in its place so the lane computes junk, not NaN or Inf |
| `hypot` fallback in the symmetrisation | `merge(cos_psi/norm_psi, 1.0_wp, norm_psi > 0)` |
| `corot_logvec` small-angle branch | `fac = merge(0.5_wp, ang/max(s,tiny), s < 1e-10)` |
| zero-area `fatal` in the mass branch | one `any(area <= 0)` test per chunk |

Bad lanes must stay finite. A NaN in a masked-off lane does no harm by itself, but it
can trigger floating-point traps if they are enabled.

### A4. The helpers become batched routines
`make_orthonormal_frame`, `corot_logvec`, `ref_geometry`, `inv_2d`,
`shell_kinematics`, `quad_area` and the `add_*_force` helpers each take `(nb, ...)`
arrays and loop over `k` inside. There are two ways to write them:
- **Explicit `do k` loops with `!$omp simd`.** This is predictable and works with ifx.
- **`elemental` on scalar components.** `gl_eps` and `lumped_nodal_mass` take and
  return scalars only, so they can become `elemental` almost as they are. This does
  not work for routines on whole arrays, like the frames, `ref_geometry` or
  `shell_kinematics` (`grad = matmul(u_def, dNdx)`).

`matmul` on per-element 3x3 or 6x4 matrices does **not** vectorize across elements.
In the vectorized path every small product is written out with `k` innermost.

### A5. `corelem` is rewritten
The loop structure stays: integration points outside, nodes inside, and the
`shell_kinematics` → material → `add_*_force` sequence of each point. Every scalar
(`detJ_ip`, `u0x`, `phix`, `sig(i)`, ...) becomes an `(nb)` vector, for example in
`add_mb_force`:

```fortran
f_int(:,1,aNode) = f_int(:,1,aNode) + wdetJ(:)*( &
     dNdx(:,aNode,1)*sig(:,1) + dNdx(:,aNode,2)*sig(:,3) + ... )
```

The nonlinear-strain flags are compile-time `parameter`s, so their `if` blocks stay
uniform across lanes. The sums over nodes and integration points still run in order
within each lane. Only the arithmetic is spread across lanes, so the summation order
does not change.

### A6. The material needs a batched call
`mat%response(eps, sv0, sv1, sig, dtime)` is a type-bound call made once per
integration point per element, through `ip_state_update`. Batching needs a second
deferred binding:

```fortran
procedure(response_batch_i), deferred :: response_batch
! eps(n, 8), sv0(n, nstatev), sv1(n, nstatev), sig(n, 8)
```

This touches `material_base`, `linear.fypp` and `pann.fypp`:
- **Linear:** the sparse product of `response_linear`, with `k` innermost. Not
  `matmul(eps, transpose(c0))`: most of `c0` is zero.
- **PANN:** this is where batching pays. `response` is one forward and one backward
  sweep of the net (`value_and_jacobian`, see the efficiency backlog). For `n` inputs
  each sweep's matrix-vector products become matrix-matrix products: `W X` forward,
  `Wᵀ GY` backward with the stored transpose `wt`. The encoding, normalization and
  activations act per column. On the 128-wide net that is a real GEMM. On SemiCyl's
  32-wide net the gain is mostly fewer calls and SIMD across the batch, so it has to
  be measured.
- **The kernels:** the real matvec kernels `affine_r`/`linmap_r` are kept out of line
  (`579abf1`) because ifort's inlined copies ran 2.5 times slower in the Abaqus build.
  A batched kernel has the same risk, so it is timed in the Abaqus build
  (`just bench-abaqus`), not only under fpm.

Neither material has state (`nstatev = 0`), so `sv0`/`sv1` are empty for now. The
interface keeps them for a material with history; its slices `svars(k0+1:k0+n, ...)`
are contiguous in `k`. Passing `svars(kblock, :)` to an assumed-shape `sv(:)`, as
`corelem` does now, makes a strided descriptor, or a copy.

The damping pass needs no material call: `shell_damping_force` multiplies by
`mat%c0`, which batches as a dense `(n, 8) × (8, 8)` product (the PANN's `c0` is
full).

### A7. Consequences for the backlog
- **Item 1 is done** (Part B). The batched interface does not have to support the
  old K·v probe with a throwaway state copy.
- **Items 2, 6 and 13 are done.** The area and the lumped mass are each one helper
  (`quad_area`, `lumped_nodal_mass`), so each is converted once.
- **Item 5 is done** with explicit loops: `dx_curr_glob` is formed once, and
  `frame_curr` is rotated in place by a scalar loop. Both carry over with `k` innermost.
- **Item 10 comes before A6.** It adds the energy density to `response`. Doing it
  first means `response_batch` is designed once, with that output.
- **Item 12 is done.** `just bench-abaqus` times the build Abaqus runs, which is
  where batched kernels have to be timed (see A6).
- **Item 9 is replaced by Part C.** Its per-element `matmul`s would not have
  vectorized across elements. Part C keeps the `(nDofNode, nNodes)` order as the
  trailing dimensions after `nb` and writes the frame products as explicit loops.
- **Item 3 (cache geometry that never changes)** combines well with this: cached
  `dNdx`/`detJ` in `svars` are already laid out as `(nblock, ...)`.

### A8. Verification
Results are **not** bit-identical. FMA contraction, vector math routines for `acos`,
`sqrt` and `hypot`, and different instruction choices change rounding, and so does a
GEMM that adds in a different order than the matvec. The driver comparison (see
`shell4-vuel-efficiency.md`) needs a relative tolerance of about 1e-12 in double. The
driver also needs:
- an `nblock` that is not a multiple of `nb`, to cover the remainder chunk;
- for the element vectorization, a deliberately degenerate element, to check that
  masking keeps the bad lane zeroed and leaves its neighbours alone.

### A9. Order
The profile (A0) points at the material, so:
1. **Item 12 (done):** `just bench-abaqus`, a timing recipe for the Abaqus build.
   Its baseline is in `shell4-vuel-efficiency.md`.
2. **Item 10:** the energy density in `response`.
3. **Batch only the material.** Split `corelem` at the material call:
   - pass 1, per element: frames, `u_def_loc`, and `eps` at the 5 points, into
     `eps(nblock*nIP, 8)`;
   - one `response_batch` call for the whole block;
   - pass 2, per element: the `add_*_force` assembly, `svars` output, damping,
     back-transform and projections.

   Pass 2 needs what pass 1 built (`frame_curr`, `x_curr_glob`, `x_cen_curr`, `dNdx`,
   `detJ`, `u_def_loc`, and `grad`/`phi` per point), about 150 values per element. Either
   keep them in `(nblock, ...)` arrays, or recompute the cheap ones. The element stays
   scalar.
4. **Full vectorization (A1–A5)** only if a profile after step 3 still points at the
   element, or linear runs become the bottleneck.

---

## Part B: replace the damping probe with the initial section stiffness (backlog item 1, done)

### B1. What the code did
The Rayleigh-β term adds `betaR * K * ve` to the local force, where `ve` holds the
frame-projected nodal velocities. The wrapper got `K * ve` by calling `corelem` a
second time with linear kinematics and `ve` in place of `ue`, on a copy `svDamp` of
the element's state. That made 5 more `mat%response` calls.

### B2. Why it was wrong for the PANN and expensive for everyone
`corelem` evaluates `r8 = mat%response(e8)` at each integration point, where
`e8 = B ve` is a *velocity strain* (units 1/s).

```text
linear:  response(e) = C e        ->  response(B ve) = C B ve = K ve       correct
PANN:    response(e) = dpsi/de(e) ->  response(B ve) = resultants at a
                                      "strain" equal to B ve               not K ve
```

- For the PANN this is only close to `C0 B ve` while `|B ve|` is small compared with
  the strain range the net was trained on. Its magnitude depends on the time scale of
  the problem, not on the deformation, so in fast phases the net was evaluated far
  outside its training range.
- It cost 5 extra `mat%response` calls per element per increment, which roughly
  doubled the material cost for the PANN. It also gathered all of `svars(kblock,:)`
  into `svDamp` and wrote ε/σ into that copy, only to throw it away.

### B3. The fix
Stiffness-proportional damping is defined with a fixed stiffness. Take the **initial
section stiffness** `c0 = d sig / d eps` at zero strain, stored once per material at
load time, and compute

```text
fld = sum over the 5 points of  B^T (c0 B ve) w detJ   +  drilling penalty
```

with linear kinematics and the same quadrature as `corelem`.

- **Linear material:** `c0` is the ABD matrix that `response_linear` multiplies with,
  so `fld` is the same as before.
- **PANN:** `c0` is the Hessian of the dimensional potential at zero strain. It
  carries the bending and shear stiffness the net learned, which `emod`, `nu` and `t`
  alone would not. There is no `kappaS` for the PANN.

`c0` costs 64 values per material and an 8x8 matvec per integration point, which is
negligible next to a forward pass of the net.

### B4. What was done
One concern per step, each verified before the next.
- **1a. The Bᵀσ assembly is in `pure` helpers** (`add_mb_force`, `add_shear_force`,
  `add_drill_force`), shared by `corelem` and the damping routine. They take
  `wdetJ = detJ*wgt`, the first product in the old expressions, so the arithmetic
  stayed the same. Driver dump bit-identical.
- **1b. Every material carries `c0`** (`material_t%c0(8, 8)`, set by `load`).
  - Linear (`precompute_ABD`): the membrane, bending and shear blocks.
    `response_linear` multiplies out only its nonzero entries.
  - PANN (`init_normalization`): the Hessian of `potential`, so the
    nondimensionalization goes through the chain rule. `emod`, `nu` and `gref` are
    read off its membrane block. It is symmetric only to rounding.
  - Tests: the linear `c0` against the closed form and against `response`; the PANN
    `c0` for symmetry, against `emod`/`nu`/`t`, and against central finite
    differences of `response` (about 1e-6).
- **1c. `shell_damping_force(dNdxIP, detJIP, ve, mat, fd)`** computes `fld` from
  `shell_kinematics` with both nonlinear flags `.false.`, `r8 = matmul(mat%c0, e8)`
  (dense on purpose: the PANN's `c0` is full) and the 1a helpers. It replaced the
  second `corelem` call, `svDamp` and `eIEd`.
  - **slot 1 (linear):** driver dump byte-identical.
  - **slot 2 (PANN):** only `rhs` changes. With the driver's velocities scaled down,
    the gap between the old probe and `c0` shrinks with the square of the scale, as
    it must for a linearization:

    | velocity scale | max\|new − old\| | relative to the velocity-dependent `rhs` |
    |---|---|---|
    | 1e-3 | 3.6e-7 | 0.9 % |
    | 1e-2 | 4.0e-5 | 10 % |
    | 1e-1 | 8.5e-2 | 2200 % |

    At the driver's full velocities (velocity strains around 2/s on 5 cm elements)
    the old probe was far outside the linear range.
  - **cost:** the PANN element call dropped from about 210 to 104 µs (fpm build,
    before the analytical gradient); the linear one stayed at about 0.6–0.7 µs.
- **1d.** `corelem` reads `NL_MEMBRANE_STRAIN` and `NL_CURVATURE` directly. Driver
  dump byte-identical to 1c.
- **Still owed:** a SemiCyl slot-2 run against one from before item 1 (see
  Verification in `shell4-vuel-efficiency.md`).

### B5. Out of scope, but noted
- For the PANN, `emod`, `nu` and `gref` come from the membrane block of `c0`. For the
  linear material they are still the input parameters; there `gref = c0(3,3)/t`.
- A *tangent* stiffness at the current strain would be closer for a stiffening
  material, but it needs the second-order AD type in every call. The initial
  stiffness is the standard, cheap choice.

---

## Part C: one memory layout for the element

### C0. What Abaqus fixes, and what that allows
| argument | shape Abaqus passes | memory order |
|---|---|---|
| `u`, `du`, `v`, `a`, `rhs` | `(nblock, ndofel)`, DOF `6*(node-1)+i` | element, DOF in the node, node |
| `amass` | `(nblock, ndofel, ndofel)` | the same, twice |
| `coords` | `(nblock, nnode, mcrd)` | element, **node, direction** |
| `svars`, `energy` | `(nblock, nsvars)`, `(nblock, 12)` | element, value |

- `vuel` is an external that Abaqus calls by address, so the dummies can be declared
  in any shape with the same memory order: `u(nblock, nDofNode, nNodes)` and
  `amass(nblock, nDofNode, nNodes, nDofNode, nNodes)`. That removes every
  `iu … irz` index. It needs `nnode`, `ndofel` and `mcrd` to match the parameters,
  so those checks are `fatal` and come before any array is touched.
- `coords` has node before direction, the other way round from `u`. It is reordered
  in one place, a gather of 12 values per element.

### C1. The layout
- **Component first, node second**: `(nDofNode, nNodes)` for six DOFs per node,
  `(nDimSpace, nNodes)` for positions, `(nDimSurf, nNodes)` for in-plane
  coordinates. That is Abaqus's order without `kblock`, so an element is read with
  `ue = u(k,:,:)` and written with `rhs(k,:,:) = f`. `corelem` already uses it.
- **Frames are `(3,3)` with the basis vectors as columns.** Global to local is
  `b(i,n) = dot(frame(:,i), a(:,n))`, local to global
  `b(:,n) = sum_j frame(:,j)*a(j,n)`. Both run over contiguous columns, and neither
  needs a transpose.
- **The 24 DOFs are 8 three-vectors.** The rotation helpers take `a(3, m)`, so one call
  turns all translations and rotations of `f_loc(nDofNode, nNodes)`, passed whole
  (sequence association of a contiguous local).
- **The helpers use explicit small loops, not `matmul`.** That keeps the summation
  order, so every step can be checked for a byte-identical `vuel_dump`.
  `matmul` on 3x3 matrices does not vectorize across elements either; the loops only
  gain a leading chunk index for Part A.
- **The wrapper is the Abaqus adapter only.** The force body moves into
  `element_shell4_core` as one per-element procedure, `shell4_force`, that returns
  `ok` instead of jumping to a label. The wrapper looks up the material, dispatches
  on `lflags`, gathers `x_ref`, `ue` and `ve`, calls it and scatters `f`, `e_int`
  and `dtimeStable`.
- **The filter's scratch arrays are held by the caller**, in one
  `type(shell4_work_t)` variable of the VUEL. Abaqus's compile flags NaN-fill every
  local array on every call (backlog item 14), and the flags are not ours to change.
  As locals of `shell4_force` the arrays cost about 0.3 µs per element; held by the
  VUEL they are filled once per block. In Part A the type's components gain the
  leading chunk index like everything else.
- **Out of scope:** the `svars` layout, the inside of `corelem` and the material
  call. They belong to A6.

### C2. Steps
One concern per step. Each gives a byte-identical `vuel_dump` (after `just clean`)
and passes `just test`.
- **C1 (done).** Declare `u`, `du`, `v`, `a` and `rhs` as `(nblock, nDofNode, nNodes)` and
  `amass` as 5-D. Make the size checks fatal and put them first. Replace the
  `iu … irz` indexing with `(k, i, node)`. The mass branch sets the diagonal
  `amass(k,i,n,i,n)` from a nodal mass 6-vector.
- **C2 (done).** Gather and scatter. Per element, load `x_ref(3,4)` (the one `coords`
  reorder, shared with the mass branch), `ue(6,4)` and `ve(6,4)`. Build the global
  force in a local `f(6,4)`, do the net-force and net-moment removal and the mass
  damping on it, and store it once.
- **C3 (done).** Frame helpers with explicit loops: the covariant basis, global to local,
  local to global and the relative rotation. They replace the duplicated basis loops,
  both projections, the rotation of `θ` into `u_def`, the `v_def` block and the
  back-transform.
- **C4 (done).** Move the force body into `element_shell4_core` as `shell4_force`,
  with its scratch in `shell4_work_t`.
- **C5 (done).** Time it with `just bench-abaqus` (both slots, against 0.62 / 4.38 µs
  in single) and the fpm `time_vuel`, and update the backlog. Result: 0.63–0.64 /
  4.43–4.46 µs; see item 9 of the backlog.

### C3. Then Part A
`shell4_force` and the C3 helpers gain a leading `(nb)` index with the `k` loop
innermost. The gather becomes `u(k0+1:k0+n, :, :)`, the scatter
`rhs(k0+1:k0+n, :, :) = f`, and `degenerate` a mask (A3). The layout does not change
again. Item 3 (caching the reference geometry in `svars`) fits on either version.
