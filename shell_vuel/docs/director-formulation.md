# shell4 VUEL: from the corotational element to the director formulation

Plan for moving `src/element/shell4_core.fypp` and `src/subroutine/shell4_vuel.f90`
to the formulation in the Obsidian note
`Work/Explicit Shell Element/Explicit Shell Element v0.3.0dev5.md` (section numbers
below refer to it). The element changes from a corotational small-rotation core to a
total-Lagrangian director element.

Almost all of the change is in `shell4_core.fypp`, and the core should shrink by about
200 lines (an estimate). The material interface, Voigt order, output module,
`VEXTERNALDB` and `join_state.py` stay as they are.

**Status: all steps done, with `DAMP_BETA = 0`.**
Decisions 1 and 3 are made. Decisions 2 and 4 are recommendations that are still open;
step 2 follows them.

## Where the code and the note differ

| Topic | Code today | Note | Change |
|---|---|---|---|
| Kinematics | Corotational filter, `frame_curr`, `theta_rigid` | Strains directly from `x` and `d` (17.11) | Remove the filter |
| Rotations | `u(4:6) - theta_rigid`, additive | `exp(du(4:6))` applied from the left (7.10) | New state in `svars` |
| Strains | Linear κ, small-rotation γ | `x,α·d,β` and `x,α·d` | Rewrite `gl_eps` and `shell_kinematics` |
| Forces | Local forces, rotated to global | `Bᵀσ` in global components (18.7) | Rewrite `add_mb_force` and `add_shear_force` |
| Self-equilibrium | Removes net force and moment | Holds by construction | Remove |
| Drilling | Penalty on the rotation relative to the frame | Penalty on the angle `ϑ` (18.15)–(18.19) | Rewrite `add_drill_force` (steps 2, 3a) |
| Rotary inertia | `j_I` plus fictitious `ROT_INERTIA_ALPHA` part | `j_I` scaled by `R^e` (18.10), (18.10a), (18.10b) | Add `rotary_scale` (step 6) |
| β damping | Local `K0·v` on corotated velocities | `Bᵀ` of viscous resultants on the strain difference (18.23), (18.24) | Port it (step 4) |

Already matching:

- Node order, shape functions and the frame at the element centre.
- The lumped translational mass, with the weight `A/4` of (18.10).
- `ref_geometry` and the Voigt order of `eps` and `sig`.
- The rotation sign: `phix = ry` and `phiy = -rx` are exactly `θ × N`.
- The `rhs` sign, and `jIntForceAndDtStable = 2`, since SemiCyl runs complete with
  that value.

Open "verify" notes in the note that the code answers:

- §16.2: the node order is correct.
- §16.14: `J` is upper triangular only at the centre. `ref_geometry` inverts a general
  2×2, so the code does not rely on it.

## Decisions

1. **What to store: decided.** Store the offset `R̄_I = R_I − I` (36 `svars`, §18.8). The
   first choice of no drilling stiffness is reversed in step 3a. A single-precision test
   over 967,000 increments, with synthetic increments, gave these results:

   | | `R_I` | `R − I` | `Δd` |
   |---|---|---|---|
   | Worst director error, up to about 1 rad | 4.7e-4 | 2.7e-4 | 7.0e-4 |
   | Worst kink angle error (rad) | 2e-8 | 5e-8 | 1e-3 |
   | Update per element call (ns) | 112 | 139 | 59–80 |

   - Zero `svars` mean `R_I = I`, so it needs no first-call initialisation.
   - All elements at a node hold the same rotation, so kink angles stay almost exact.
   - It costs 24 more `svars` than `Δd` and about 60–80 ns per call. The timing comes
     from an isolated loop, not `just bench-abaqus`.
   - `R_I` was more accurate than `R − I` only in the fast case, 3 rad at increments of
     1e-5.
2. **Quadrature: keep 2×2 plus one-point shear.** This needs no code change, and §18.11
   leaves quadrature open. It keeps the two spurious modes the element is expected to
   have today: `w` hourglass and θ-spin. Removing the penalty adds the 4 drilling
   modes: the prototype found 12 zero modes, against the 8 expected for today's element
   (not measured).
3. **Rotary inertia: the scaling `R^e` of (18.10a), as in Abaqus/Explicit, in place of
   `ROT_INERTIA_ALPHA`.** For one SemiCyl element, without damping, the stable step is
   8.1× the current `dtimeStable` with `R^e`, 8.6× at α = 0.8 and 2.04× at α = 0.
   - `DAMP_ROT` keeps its value, which still comes from α = 0.8. The rotational damping
     force is therefore 14% lower on SemiCyl than at α = 0.8. Step 8 replaces this value.
   - The current time step ignores the rotational limit, roughly
     `dt_rot ≈ sqrt(ρt³/(3·c0(7,7)))`. That gives 2.13e-4 against 2.11e-4 from the
     eigenvalue, and it matters as `t/L` falls.
4. **Damping: keep it, but rewrite β damping on strain rates.** §18.10 covers it, and
   SemiCyl has been sensitive to it before: it failed at t ≈ 16 when the damping area
   changed.

## Steps

### 0. Prepare

- Record `just bench-abaqus` timings.

**Done.** Baseline at `0e1fb12`, from
`just bench-abaqus simulations/SemiCyl/latest/materials.json single`: SemiCyl materials,
single precision, logical processor 2, three runs.

| | µs |
|---|---|
| net value | 0.25 |
| net gradient, `dual1_n8` | 0.67–0.68 |
| net Hessian, `dual2_n8` | 6.16–6.17 |
| `material%response` | 0.70 |
| element call, linear (slot 1) | 0.64 |
| element call, PANN (slot 2) | 4.40–4.45 |

### 1. Add the state, with forces unchanged

- Put `R̄` after the integration-point blocks, so the existing offsets and
  `test_shell4_output` stay valid.
- Change the output call in `shell4_vuel.f90` to `1:nIP*nsv_per_ip(mat)`.
- Pass `du` and `kinc` into `shell4_force` and add `update_rotations`, per column `j`
  (18.13), (18.14):

  ```fortran
  r = Rbar(:, j)                                               ! r = R(:, j)
  r(j) = r(j) + 1
  c = cross(dphi, r)
  Rbar(:, j) = Rbar(:, j) + a*c + b*cross(dphi, c)             ! a, b from a series for small angles
  ! when mod(kinc, 1000) == 0
  S = Rbar + transpose(Rbar) + matmul(transpose(Rbar), Rbar)   ! S = R^T R - I
  Rbar = Rbar - 0.5*(S + matmul(Rbar, S))
  ```

- Set `nsvars` to 116 in `simulations/SemiCyl/latest/run.py`, `vuel_dump`, `time_vuel`
  and `vuel_gradient`.
- **Check:** `rhs` stays byte-identical.
- **Check with a short Abaqus run, logging one element:**
  - `du = 0` on the first call.
  - Exactly one force call per increment. This is a new risk, because a repeated call
    would apply the rotation twice.
  - `du(4:6) = dtimeCur*v(4:6)`.
  - `kinc` takes each multiple of 1000 once, so all copies of `R̄_I` are corrected in
    the same increment.

**Done.** `update_rotations` runs in `shell4_force`, and `test/test_shell4_core.f90` covers
it.

- `vuel_dump`, with nonzero `du` added: `amass`, `rhs`, `energy`, `dtimeStable` and the
  first 80 `svars` are byte-identical to `0e1fb12`.
- Short SemiCyl run, slot 1, single precision, t = 0.25, 2419 increments, logging
  elements 1 and 11:
  - `dtimeCur = 0` in two calls at `kinc = 0`, for `kstep` 0 and 1. `du` is zero at
    `kinc = 1`. It is not zero everywhere at `kinc = 0`: at `kstep` 1, on rank 0 of a run
    with domains, `du(4:6)` holds unrelated values, up to 1.5, so `shell4_force` skips the
    update at `kinc = 0`. Elements 1 and 11 are on other ranks, so this log missed it.
  - One force call per increment from `kinc = 1`, with no repeated or missing `kinc`.
  - `du(4:6) = dtimeCur*v(4:6)` exactly.
  - Rotation increments reach 4e-5, about 40 times the 1e-6 of the storage test, and
    `R^T R − I` stays below 1.1e-10.

### 2. New strains and forces (the actual switch)

- `corelem` takes `x_ref_glob`, `u_glob`, `dd_I = R̄_I N^e` and `N^e`, and returns forces
  in global components. `f_int` keeps its `(nDofNode, nNodes)` shape.
- Use the general form from §9, written in `u`:

  ```fortran
  eps(1) = dot(Xa1, ua1) + 0.5*dot(ua1, ua1)               ! ua = u,α   Xa = X,α   xa = Xa + ua
  eps(2) = dot(Xa2, ua2) + 0.5*dot(ua2, ua2)
  eps(3) = dot(Xa1, ua2) + dot(Xa2, ua1) + dot(ua1, ua2)
  eps(4) = dot(xa1, da1)                                   ! da = sum(N_I,α dd_I)
  eps(5) = dot(xa2, da2)
  eps(6) = dot(xa1, da2) + dot(xa2, da1)
  eps(7) = dot(Xa1, dd_ip) + dot(ua1, d_ip)                ! dd_ip = sum(N_I dd_I), d_ip = N + dd_ip
  eps(8) = dot(Xa2, dd_ip) + dot(ua2, d_ip)
  ```

  This equals (17.11) on flat elements and avoids `x·x − 1` cancellation in single
  precision. It also keeps warped elements strain-free, which matters because
  `vuel_dump` uses warped quads and §17.9 leaves them open.
- Forces at the 2×2 points and the centre (18.7), written as explicit sparse sums:

  ```text
  2×2 points:  f_I += w[N_I,1(xa1 s1 + xa2 s3 + da1 s4 + da2 s6) + N_I,2(xa2 s2 + xa1 s3 + da2 s5 + da1 s6)]
               m_I += w d_I × [N_I,1(xa1 s4 + xa2 s6) + N_I,2(xa2 s5 + xa1 s6)]
  centre:      f_I += w (N_I,1 s7 + N_I,2 s8) d_ip
               m_I += w N_I d_I × (xa1 s7 + xa2 s8)
  ```

- Reduce `shell4_force` to: reference frame, `ref_geometry`, `update_rotations`,
  `corelem`, mass damping.
- Leave β damping out until step 4.
- **Check:** `just clean`, then `vuel_gradient`, driving rotations through `du` so its
  spin check targets `δθ`. The additive check is no longer meaningful.

**Done.** `corelem`, `gl_eps`, `shell_kinematics`, `add_mb_force` and `add_shear_force` are
rewritten, in global components. `add_drill_force` and `shell_damping_force` are gone, the
latter because it needed the old helpers. The current frame, the rigid rotation and the
self-equilibrium projection are gone from `shell4_force`, so a collapsed current element
no longer sets `ok = .false.`. The state in `svars` keeps its layout.

- `vuel_gradient`, double precision, on a warped quad: force and moment errors against the
  energy gradient are 1e-9 or less, with and without a large rigid rotation. That rotation
  changes the energy by 2e-13. A rigid motion alone gives energy 2e-28 and `max|rhs|` 7e-12.
  Before this step the errors with the rotation were up to 0.61, and the energy changed by
  10.8%.
- A one-off driver with a literal, dense transcription of (17.11), (18.1)–(18.3), (18.7) and
  (18.8), on a flat trapezoid in a general orientation, with rotations up to 0.3 per
  component: strains differ by 5e-15 at most, `rhs` by 2e-15 relative.
- `vuel_dump` has no NaN or Inf. Its `rhs` and `energy` no longer match the old baseline, as
  expected.
- Abaqus build, SemiCyl materials, single precision, three runs: slot 1 0.43 µs against
  0.69–0.72 µs after step 1, slot 2 4.04–4.11 µs against 4.37–4.43 µs. Part of this is the
  β damping pass that step 4 would add back.

### 3. Add element tests

Add to `test/test_shell4_core.f90`:

- Zero strain initially.
- Rigid rotation about two axes in sequence, as the §18.8 test describes.
- Self-equilibrium.
- Forces against the energy gradient.
- Strains and forces against the literal (17.11) and (18.7), as in the one-off driver of
  step 2.

**Done.** The suite has these five, plus objectivity under a superposed rigid motion and
the zero moment about the director of §18.5. All use the linear material of slot 1, with
`v = 0`.

- `just clean`, then `just test`: all pass.
- Ten deliberate errors in the element, one at a time, were each caught: wrong signs, lost
  terms, wrong weights, `RᵀN` for `RN`, `N` for `d_I`, and no rotation update.
- Only the comparison with the note caught a shear weight of 1 instead of 4. The energy
  shares that weight, so the gradient test cannot see it, and rigid motion has no shear.
- Not covered: the mass damping (`v = 0`), the PANN, and single precision. The tolerances
  scale with epsilon, but the suite ran in double only.

### 3a. Drilling stiffness

The first SemiCyl runs of steps 2 and 3 showed that the element needs one, §18.9. Without
it, the drilling rotations at the load point grow from round-off and the node ends at a
rotation of π about its director, at t ≈ 16 to 40 depending on the damping. `U2` at
t = 100 is then 2.12–2.19 against 1.750 for S4R.

- Add `add_drill_force` to `corelem`, (18.15)–(18.19), with `x,α` and `u,α` of the centre
  taken from the shear point.
- Use `ϑ = atan2(S, C)` with `DRILL_SCALE = 1.0e-2`.
- Reduce `DAMP_TRANS` and `DAMP_ROT` to one tenth of their values.
- **Check:** energy gradient, objectivity and rigid rotation with the term included,
  `ϑ` beyond π/2, a symmetric gradient without a moment, the literal (18.15)–(18.19).

The prototype runs behind these values are in the Obsidian note
`Drilling stiffness (draft for v0.3.0dev2).md`.

**Done.** `add_drill_force` is in, and the suite covers the checks above. Eleven deliberate
errors in the term and the `kinc = 0` skip were all caught. SemiCyl from the real source,
4 domains, single precision, at t = 100:

| Run | `U2` | `ALLIE` | `ALLKE` | Work lost | `SumRF2` | Largest off-axis `UR` |
|---|---|---|---|---|---|---|
| S4R | 1.750 | 1248 | 21 | 6.4% | −1976 | 0.059 |
| Slot 1 | 1.736 | 1328 | 0 | 2.5% | −2000 | 0.000 |
| Slot 2 | 1.756 | 1332 | 0 | 2.7% | −2000 | 0.005 |

- Both match the prototype: `U2` to all four digits, `ALLIE` to 0.1.
- The jobs took 84 s and 474 s.
- Without any damping, `U2` is about 2.05. Step 8 explains this.
- Not covered: slot 2 in the element tests, as in step 3.

### 4. Rayleigh-β damping

This keeps stiffness damping available as an option. SemiCyl does not need it: one tenth of
the mass damping gives `ALLKE` ≈ 0 and a settled reaction on 20×20 and 40×40 and with slot 2.

- Add `f_damp = Bᵀ c0 (B q̇)`, where `ḋ_I = ω_I × d_I`.
- This reuses the force helpers and needs one small strain-rate routine.
- Evaluated at mixed time levels, it does not vanish for rigid motion: the error is
  `(Δt/2)‖v,α‖²`. The strain difference `(ε^{n+1} − ε^n)/Δt` from `svars` avoids this; see
  §18.10.

**Done, and off by default** (`DAMP_BETA = 0`). `corelem` adds
`β c0 (ε^{n+1} − ε^n)/Δt`, (18.24), to the resultants of the forces at each point, not to the stored
resultants or the energy. The strain difference replaces the `B q̇` of the first bullet, so
there is no strain-rate routine. `c0_times` multiplies by `c0`: sparse for the linear
material, whose `c0` has 12 nonzero entries, and dense for the PANN, whose `c0` is full.

The suite covers it against a literal `Bᵀ`, for rigid motion, self-equilibrium, positive work,
the energy and stored state, and `Δt = 0`. Twelve deliberate errors were all caught. SemiCyl
from the real source, 4 domains, single precision, at t = 100:

| Run | `U2` | `ALLIE` | `ALLKE` | Work lost | `SumRF2` |
|---|---|---|---|---|---|
| Slot 1, `β = 0` | 1.736 | 1328 | 0 | 2.52% | −2000 |
| Slot 1, `β = 2e-5` | 1.736 | 1328 | 0 | 2.55% | −2000 |
| Slot 2, `β = 2e-5` | 1.756 | 1332 | 0 | 2.73% | −2000 |
| Slot 1, `β = 2e-5`, no mass damping | 2.030 | 1364 | 4.5 | 9.2% | −2121 |

- `β = 0` gives the same values as step 3a. `β = 2e-5` is stable and hardly changes the
  result, which has settled anyway.
- `β` does not replace the mass damping. Without that, the run does not settle and stays near
  the undamped `U2` of about 2.05. That fits `η = cK λ/2`, which is small for slow modes. These
  runs have the old long-edge condition of step 8, so they probably show its flutter, but that was
  not tested with `β`.
- There is no viscous part on the drilling stiffness, whose `ϑ^n` would need four more
  `svars`, so only `DAMP_ROT` damps the drilling rotation.
- Not checked: whether `dtimeCur` is the time between the two strain states when the increment
  changes. In SemiCyl, `dtimeCur = dtimePrev` throughout, and `du` is still zero in the
  increments logged. At `kinc = 0`, `dtimeCur = 0`.
- Not covered: slot 2 in the element tests, as in step 3. `dtimeStable` does not include the
  reduction by `η`.

### 5. Clean up

- Remove `corot_logvec`, `frame_rotation`, `to_global`, the `NL_*` flags and unused
  `shell4_work_t` members.
- Update the module and VUEL headers. `gref` stays, for the drilling stiffness.

**Done.** The routines, the flags and 19 members of `shell4_work_t` are gone. `DAMP_BETA` stays
for step 4. The headers were already current.
`vuel_dump` is byte-identical before and after, with `just clean` in between, and the suite
passes.

### 6. Rotary inertia scaling

This replaces the former step on the mass weights `w_I = ∫N_I dA`: (18.10) uses `A/4` for
both masses, as the code does.

- Compute `L` (18.10b) and `R^e` (18.10a) from the reference geometry, and use
  `m_rot = R^e·ρt³/12·A/4` in both the mass and damping paths.
- Remove `ROT_INERTIA_ALPHA`, and keep the value of `DAMP_ROT` (decision 3).
- Rerun SemiCyl. On its mesh, `R^e` = 19.36 against `1 + αA/t²` = 22.60 at α = 0.8.

**Done.** `rotary_scale` gives `R^e`, and `lumped_nodal_mass` uses it in both paths, so the
damping mass still equals `amass`. SemiCyl at t = 100, against α = 0.8:

| Run | `U2` | `ALLIE` | `ALLKE` | Lost work | Reaction |
|---|---|---|---|---|---|
| Slot 1, α = 0.8 | 1.7363 | 1327.6 | 0.000 | 2.52% | 2000.0 |
| Slot 1, `R^e` | 1.7363 | 1327.6 | 0.000 | 2.45% | 1999.3 |
| Slot 2, α = 0.8 | 1.7559 | 1332.0 | 0.000 | 2.70% | 2000.1 |
| Slot 2, `R^e` | 1.7559 | 1332.0 | 0.000 | 2.62% | 1999.5 |

### 7. Validate and document

- Run the rigid-rotation test in Abaqus with prescribed `VR`.
- Run SemiCyl slot 1 against S4R and check the energy balance, then slot 2. For
  reference, `U2` at t = 100 is 1.750 for S4R and 1.855 for today's VU1.
- Repeat in `DOUBLE_PLUS_PACK` to see the effect of precision.
- Rerun `just bench-abaqus`, and regenerate the `vuel_dump` baseline, since the old one
  no longer applies.
- Update `shell4-vuel-efficiency.md`.

**Done.**

**Rigid rotation.** Nine nodes and four elements, with a kink and a warped corner, away from
the origin. `VR` is prescribed at all nodes, with `u` from a periodic amplitude that is exact
for `Q2 Q1 X`: a quarter turn about `E1`, then one about `E2`, about 15000 increments each.

| Run | Largest `ε`, `κ` | Largest `γ` | Largest `σ` | `ALLIE` | Forces, moments |
|---|---|---|---|---|---|
| Slot 1, double | 4e-15 | 4.5e-13 | 9e-8 | 3e-21 | 6e-8, 3e-9 |
| Slot 2, double | 3e-15 | 9e-14 | 2e-8 | 1e-22 | 6e-8, 6e-10 |
| Slot 1, single | 3e-5 | 3.0e-4 | 59 | 1e-3 | 10, 1.9 |
| Slot 2, single | 2e-5 | 3.2e-4 | 64 | 1e-3 | 11, 2.0 |
| Slot 1, single, update from the right | 3e-5 | 1.01 | 2e5 | 16300 | 41200, 4030 |

- Forces and moments come from runs without mass damping, which also acts on a rigid motion.
  Forces are the reactions minus `M a`, with the centripetal `a` and the largest `M a` being 1.
  The last row is the exception: it has mass damping, and gives the reactions themselves.
- In double, the test passes to rounding. The lost increment that `kinc` restarting per step
  could have caused does not occur.
- In single, the shear is the director error of decision 1, 2.7e-4 in the storage test.
- With the update from the right, the first rotation is unaffected and the second fails, as
  §18.8 predicts.

**SemiCyl.** 4 domains, at t = 100:

| Run | `U2` | `U2`, t > 95 | `ALLIE` | `ALLKE` | `ALLAE` | `ALLWK` | Lost work | `SumRF2` | Wall time |
|---|---|---|---|---|---|---|---|---|---|
| S4R, single | 1.7391 | 1.733–1.739 | 1247.7 | 21.1 | 62.5 | 1355.9 | 6.43% | −2016.3 | |
| S4R, double | 1.7502 | 1.739–1.754 | 1307.0 | 23.6 | 60.6 | 1391.5 | 4.38% | −1975.5 | |
| Slot 1, single | 1.7363 | 1.736 | 1327.6 | 0 | 0 | 1360.9 | 2.45% | −1999.3 | 83 s |
| Slot 1, double | 1.7363 | 1.736 | 1327.6 | 0 | 0 | 1359.7 | 2.36% | −2000.0 | 98 s |
| Slot 2, single | 1.7559 | 1.755–1.756 | 1332.0 | 0 | 0 | 1367.8 | 2.62% | −1999.5 | 458 s |
| Slot 2, double | 1.7559 | 1.755–1.756 | 1331.9 | 0 | 0 | 1366.3 | 2.51% | −2000.0 | 577 s |

- **Precision.** Double changes `U2` by at most 0.0003 along the path on both slots, for 18–26%
  more wall time. Abaqus warns about round-off in single, since the run has about 967000
  increments, but it does not show in the result here. S4R changes more, by up to 0.044, because
  it has no such damping and has not settled: at t = 100 it still has `ALLKE` of about 20.
- **Correction to step 3a.** The `U2` of 1.750 and `SumRF2` of −1976 for S4R match the double run,
  and the 1248 and 21 next to them the single run, so that row mixes the two. The files in
  `simulations/SemiCyl/latest` give 1.739 and −2016, which match the single run.
- **Against S4R.** At t = 100, both slots are within 1% of S4R in either precision. Along the path,
  `U2` differs from the double S4R run by up to 0.092 on slot 1 and 0.068 on slot 2, in the snap
  between t = 40 and 50. There was no comparison with a refined mesh, so this does not say which
  element is closer to the solution. Step 8 corrects both figures: this S4R was undamped and had
  not settled.
- **Energy balance.** The damping work, integrated from the nodal velocities with (18.22) every
  0.05 time units in the double runs, against `ALLWK − ALLIE − ALLKE`:

  | Run | Lost work | Damping work, translations + rotations | Residual at t = 100 | Largest gap on the path |
  |---|---|---|---|---|
  | Slot 1 | 32.09 | 25.69 + 6.40 | 0.000 | below 0.001 |
  | Slot 2 | 34.31 | 27.48 + 6.79 | 0.04 | 9.7, at t = 55 |

  On slot 1, all the lost work is the mass damping. On slot 2, `ALLIE` is up to 1.1% too high on
  the path, and the gap closes by t = 100. That fits `e_int` being `½ ε·σ`, which is not the
  stored energy of a nonlinear material (item 10 of the efficiency backlog), but this was not shown.

**Benchmark and baseline.** Abaqus build, SemiCyl materials, single precision, three runs: slot 1
0.53–0.54 µs against 0.64 µs in step 0, slot 2 4.25–4.27 µs against 4.40–4.45 µs. `vuel_dump.txt`
is regenerated. It has no NaN or Inf, and is not tracked, like the one before.

**Not covered.**

- `dtimeCur` as the time between strain states for a changing increment, from step 4.
- Slot 2 in the element tests, from step 3.

### 8. SemiCyl long edges and the S4R reference

This explains the undamped `U2` of step 3a and makes the S4R comparison of step 7 fair. The element
formulation does not change.

- Fix `UR1` on the long edges as well, which gives `YSYMM` (`U2 = UR1 = UR3 = 0`).
- Give the S4R material the mass damping of the element, and set
  `DAMP_TRANS = DAMP_ROT = 10` so that one `alpha` matches both.
- Refine from 20×20 to 40×40.

**Done.** `simulations/SemiCyl/latest/run.py` has the condition and
`mat.Damping(alpha=10.0, beta=0.0)`. `beta` matches `DAMP_BETA = 0`. The test jobs and the tangent
script are throwaways, not in the repo.

**Cause of the undamped `U2`.** The long edges fixed `U2` and `UR3` only. `UR1`, `UR2` and `UR3` are
the components of the rotation vector, `R = exp([φ×])`
([Rotation variables](http://130.149.89.49:2080/v2016/books/stm/default.htm?startat=ch01s03ath03.html)).
Abaqus/Explicit enforces a rotation condition incrementally, so fixing `UR3` means `ω_z = 0`, not
`φ_3 = 0`. This is inferred from the manual, from `UR3` and from the tangent below; the increments were
not logged. That constraint is not integrable: spins about `x` and `y` have a commutator about `z`, so
together they reach every orientation. Node 1 reports `UR3 = −0.018` although it is fixed. The manual
warns that at least two rotation degrees of freedom should be constrained at a node with finite
rotations
([Boundary conditions](http://130.149.89.49:2080/v2016/books/usb/default.htm?startat=pt07ch34s03aus120.html)).

In spatial spin coordinates, the element tangent has the skew part `½[m×]`. At a free node, `Σm_I = 0`
cancels it. At an edge node, the reaction `m_z` remains and leaves `±m_z/2` in the (`UR1`, `UR2`)
block. This is a circulatory term, so the equilibrium can flutter although the symmetric part is
positive definite. The tangent is assembled by finite differences at the damped rest state, on slot 1,
20×20, `P = 2000`, with `DAMP_TRANS = 8.231481` and `DAMP_ROT = 324.1583`:

| Check | Result |
|---|---|
| Skew block, nodes 1, 22, 43 | 17.2446, 31.4496, 23.2091, equal to `m_z/2` in all printed digits |
| Symmetric part | positive definite, smallest eigenvalue of `M⁻¹K` 22.39 |
| Largest `Re(s)`, undamped | 64.94, at `Im(s)` = 241.27; 61–72 measured in Abaqus |
| Largest `Re(s)`, with the damping | −3.12 |
| `UR1` fixed, or the block symmetrised | no complex eigenvalues, growth 0 |

Slot 1, 20×20, double, with these coefficients unless noted, and the load held after t = 100:

| Long edges | t ≤ 100 | Disturbance | Settled `U2` | `ALLIE` | `ALLWK` |
|---|---|---|---|---|---|
| `U2`, `UR3` | damped | | 1.7363 | 1327.6 | 1359.7 |
| `U2`, `UR3` | damped | Push of 300 on 8 edge-strip nodes | 1.8508 | 1384.0 | 1744.1 |
| `U2`, `UR3` | 0.1× damping | | 1.8537 | 1280.9 | 1503.5 |
| `U2`, `UR3` | no damping | | 2.0564 | 1410.1 | 1598.0 |
| `YSYMM` | damped | | 1.7360 | 1331.4 | 1363.2 |
| `YSYMM` | no damping | | 1.7360 | 1331.4 | 1331.4 |
| `YSYMM` | damped | Push of 300, up to `U2` = 2.022 | 1.7360 | 1331.4 | 1430.7 |

Runs without damping up to t = 100 are damped in the hold, so that they come to rest.

- **Not vibration.** The 2.0564 state is static: `ALLKE` is 0 and `SumRF2` −2000.0 up to t = 200. Near
  t = 47–50, the rotation rates at the corner nodes reach about 300 rad per time unit, the edge strip
  flips through `y = 0`, and the 60° crease there relaxes. A quarter of the time increment gives the
  same growth, so it is not the time integrator.
- **Why the damping hides it.** `DAMP_ROT/2 = 162` exceeds the growth rate. With both coefficients
  scaled in single precision, `U2` settles at 1.767 (factor 0.3), 1.854 (0.1), 1.948 (0.03, jump at
  t = 51.5) and 2.000 (0.01, jump at t = 48.5).
- **Path dependence.** At the same load, the old condition has rest states from 1.7363 to 2.0564. Under
  `YSYMM`, the push returns, and S4R with `alpha` returns as well, from 1.7338 to 1.68734. That supports
  the non-integrable constraint as the reason, but does not prove it.
- **`DRILL_SCALE`** adds margin only. Without damping and with the old condition, 3e-2 still jumps
  (2.0449), 0.1 does not (1.7328). At 0.1, the skew block is about the same size (31.59 at node 22).
- **Other meshes and symmetry.** The jump also occurs at 40×40 (2.0606) and with a mirror condition on
  the midline (2.0539).

**S4R and slot 1 with the new condition and matched damping.** Single precision, 4 domains, at t = 100:

| Run | `U2` | `U3` | `UR1` | `ALLIE` | `ALLKE` | `ALLAE` | `ALLWK` | `SumRF2` | Wall time |
|---|---|---|---|---|---|---|---|---|---|
| S4R, 20×20 | 1.6889 | −0.5883 | −1.1875 | 1279.0 | 2.7e-7 | 9.1 | 1304.1 | −1999.9 | |
| S4R, 40×40 | 1.7100 | −0.5965 | −1.2310 | 1279.7 | 4.3e-7 | 2.8 | 1304.4 | −1999.9 | 19 s |
| Slot 1, 20×20 | 1.7360 | −0.6134 | −0.9092 | 1331.4 | 1.2e-5 | 0 | 1363.2 | −2000.7 | |
| Slot 1, 40×40 | 1.7188 | −0.6023 | −1.0275 | 1282.3 | 9.4e-5 | 0 | 1314.7 | −1999.7 | 591 s |
| Slot 2, 20×20 | 1.7554 | −0.6218 | −0.9138 | 1336.1 | 1.8e-5 | 0 | 1370.2 | −1999.7 | |

Slot 1 against S4R, at the same mesh:

| Mesh | `U2`, t = 30 | t = 42.5 | t = 60 | t = 100 | `U3`, t = 100 | `ALLIE`, t = 100 |
|---|---|---|---|---|---|---|
| 20×20 | −4.2% | +1.1% | +2.0% | +2.8% | +4.3% | +4.1% |
| 40×40 | −0.9% | +0.2% | +0.5% | +0.5% | +1.0% | +0.2% |

- **Convergence.** The two approach each other from opposite sides: from 20×20 to 40×40, S4R's `U2` rises
  by 1.25% and slot 1's falls by 0.99%. S4R's `ALLIE` hardly changes, and slot 1's falls by 3.7% to
  within 0.2% of it. There are only two meshes, so the limit is not known.
- **`UR1` is local to the load.** It differs by 16.5% at the load node at 40×40. The relative rotation
  between the two runs on the midline is 0.204 rad at the load node, 0.020 one and two elements away,
  and 0.002 three elements away. Its median over all nodes is 0.011 rad, with local values up to about
  0.08 rad, which were not traced. The largest displacement difference is 0.019.
- **Correction to step 7.** "Within 1% of S4R" compared with an undamped S4R that had not settled and
  had the old condition. The settled gap on 20×20 is 2.8% in `U2`. The gap of 0.092 at the snap was
  mostly the damping mismatch: at t = 42.5, it is 0.010 here.
- **S4R without `alpha`.** It leaves the symmetric solution from about t = 65–70. At t = 100, `ALLKE` is
  27, and over the last 4 time units `U2` moves between 1.673 and 1.679. Held to t = 200, `U2` stays near 1.681, with `ALLIE` 1080,
  `UR3` about −0.02 and `ALLKE` 5. So it is not at rest and not in the same state as with `alpha`, and
  the close `U2` is misleading. The cause is not known. Without bulk viscosity and with stiffness
  hourglass control it also gains kinetic energy.

**Not covered.**

- Slot 2 at 40×40 and without damping under `YSYMM`. Its `UR3` at the load node is −1.8e-3, about 100
  times that of slot 1, and this is not explained.
- `DAMP_ROT = 10` with the old condition. `DAMP_ROT/2 = 5` is below the growth rate, and the sweep at
  4.9 jumps, so this combination is expected to flutter.
- Bulk viscosity: S4R keeps the default (0.06, 1.2), and the element has none.
- Whether `alpha` acts on the rotary inertia of S4R. The manual says it multiplies the lumped mass
  matrix, but does not state this for shells.
- A nonzero `beta` on S4R.
- Whether the mechanism plays a part in the drilling growth of step 3a, or in §18.9 of the note.

## Prototype results

One element in NumPy, with the strains and forces of step 2 and the selective
integration of decision 2. A throwaway script, not in the repo.

| Check | Flat element | Warped element |
|---|---|---|
| Largest initial strain | 0 | 0 |
| Largest strain under large rigid rotation | 1e-15 | 9e-16 |
| Net force, net moment | 4e-19, 1e-19 | 2e-19, 0 |
| Force error against energy gradient | 1.5e-9 | 1.1e-9 |
| Moment error against energy gradient | 4e-11 | 5e-11 |

On a flat element, membrane strains match today's `gl_eps` to rounding. Bending and
shear differences shrink with the size of the deformation.

## Remaining risks

- **PANN inputs:** the sign and order match, but κ now includes the `x,α` factor. How
  the training data defines κ has not been checked, so confirm that before trusting
  slot 2 at large strain.
- **Drilling parameter:** `DRILL_SCALE` is calibrated on SemiCyl only. The threshold has
  been narrowed down on 20×20, with the linear material, and is unknown elsewhere.


## Two directors: a soft and a hard director with their own rotations

The element now carries two independent directors, 1 soft and 2 hard, in the formulation of
`A1_two_director_layered_shell.tex`; the shape functions stay bilinear. `shell4_core.fypp` has
`nDir = 2`, `nDofNode = 9` and `nDofElem = 36`.

- **Dofs.** Per node `[u(1:3), hard rotation (4:6), soft rotation (7:9)]` in the core, `iRot = [7, 4]`.
  Abaqus gets 8 nodes: the corner nodes 1:4 carry dofs 1:6 and the companion nodes 5:8 the soft rotation
  as their dofs 1:3. `ABQ_DOF` maps the core's order to the one of Abaqus, and the companion nodes need
  the coordinates of their corner. `tools/to_two_director.py` converts a 4-node input.
- **Strains and resultants.** 13: `[eps(3), kappa_soft(3), kappa_hard(3), gamma_soft(2), gamma_hard(2)]`,
  `nsec` and `IDX_HARD` in `material_base`. The section law is `sig = c0 eps` with a 13 x 13 `c0`,
  `rinertia(2)` for the lumped rotary masses. `svars` per element are `5 (26 + nstatev) + 72`, 202 for
  a history-free material, and `*User Element` is `nodes=8 ... variables=202` with the data lines
  `1, 2, 3, 4, 5, 6` and `5, 1, 2, 3`.
- **Material.** `shell_linear.json` as before is one hard layer. A list `"layers"` of `t, emod, nu, rho`,
  from the bottom up, with `"soft": true` for a soft layer, gives a sandwich (slot 3,
  `default_shell_sandwich.json`); `_section` in `materials_codegen.py` builds `c0` from it. The PANN has
  8 inputs and sits in the hard-director strains of the 13 only, so the soft director is idle there until
  a network for the 13 strains is trained.
- **Drilling.** The penalty acts on each director's rotations, so a section with two active directors has
  twice the drilling stiffness of one with a single director.
- **Time step.** `dtimeStable = CWAVE_SAFETY*L/c` is unchanged. The test `stable-time-step` compares it
  with `2/omega_max` of `M^-1 K` at the zero state: about 7 times below, for slots 1 and 3.
- **Tests, gfortran.** 60 tests pass, with the new `sandwich-section` and `stable-time-step`. Not run: an Abaqus
  or ifort build.
