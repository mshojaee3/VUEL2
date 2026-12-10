# nn_mlp: one `forward`, analytical derivatives at every order

`src/nn/mlp.fypp` has grown three overlapping ways to evaluate the net (see "Current
layout"). This plan replaces them with a single `forward` whose meaning depends only
on the signal type:

| signal | `net%forward(x, y)` returns |
|---|---|
| `real(wp)` | the output `y` |
| `dual1_n8` | the output and its first derivatives (`ad_value`, `ad_jacobian`) |
| `dual2_n8` | the output, first and second derivatives (`ad_hess` per output) |

Every derivative comes from the analytical Jacobian of the net, computed by a
backward sweep, never from pushing dual numbers through every layer. The plan is for
a general MLP with any number of inputs and outputs; a faster path for nets with one
output is left for later.

**Status: done** (`ebd361e` to `a5f7e50`); measured outcome under "Outcome".
"Current layout" describes the module before the plan.

## Current layout (before this plan)

| routine | types | does |
|---|---|---|
| `mlp_forward_${SFX}$` | every type | the layer-by-layer pass; bound to `propagate`, and to `forward` on `real` and `dual2_n8` |
| `mlp_forward_rule_${T}$` | `dual1_n8` only | bound to `forward`: if `n_out == 1`, `value_and_grad` plus the derivative rule; otherwise falls back to the layer-by-layer pass |
| `mlp_value_and_grad` | `real` only, `n_out == 1` only | forward sweep keeping `σ'(z)`, then one backward sweep; public |
| `check_ready`, `check_ready_grad` | – | buffer and shape guards for the above |

Three questions are answered in three different places: the signal type by the
generic interfaces, the evaluation strategy by the two binding names `forward` and
`propagate`, and the number of outputs by a run-time branch inside the rule. The
forward sweep is written twice, in `mlp_forward_*` and inside `value_and_grad`. And
the routine named `mlp_forward_*` implements `propagate`.

## Target layout

```text
forward (generic, public)
├── real(wp)      mlp_forward_real        sweep(x)                         -> y
└── dual type T   mlp_forward_${T}$       value_and_jacobian(x%v) on B     -> y%v, J
                                          y(j)%d(k) = sum_i J(j,i) * x(i)%d(k)

value_and_jacobian_${SFX}$ (private, every type)
    sweep(x, keeping σ'(z))  ->  y
    for each output j: backward sweep from e_j  ->  J(j, :)

sweep_${SFX}$ (private, every type)
    affine map, activation, layer after layer; optionally stores σ'(z)
```

`B` is the component type of `T`: `real(wp)` for `dual1_n8`, `dual1_n8` for
`dual2_n8`. This is the recursion the activations use since step 6 of
`pann-analytic-gradient.md`, with `value_and_jacobian` in the role of `*_vd`:

- On `dual1_n8`, `value_and_jacobian` runs on reals: the plain backward pass.
- On `dual2_n8`, it runs on `dual1_n8` numbers: forward-mode AD over the hand-written
  backward pass. The Jacobian then carries its own derivatives, which is what puts the
  second derivatives into `y%d`.

What goes away: `propagate`, `mlp_forward_rule_*`, the `DUAL1` fypp list,
`value_and_grad` as a public routine, `check_ready_grad`, and the run-time branch on
the number of outputs.

### The derivative rule for a general net

For `y = nn(x)` with `n_in` inputs and `n_out` outputs, and a dual input whose
direction `k` carries the tangent `x%d(k)`:

```text
y(j)%v    = nn_j(x%v)
y(j)%d(k) = sum_i J(j, i) * x(i)%d(k),        J = d nn / d x at x%v
```

The Jacobian comes from one forward sweep that keeps `σ'(z)` of every layer, and one
backward sweep per output `j`, started from the unit vector `e_j`. Each backward sweep
yields row `j` of `J`.

**Cost.** One forward sweep plus `n_out` backward sweeps, each about as expensive as
the forward sweep, plus `n_out * n_in * ndir` multiplies for the rule. For the PANN
(`n_out = 1`, `n_in = ndir = 8`) that is what the first-order rule costs today. A net
with many outputs and few derivative directions would be cheaper in forward mode
(cost ∝ `ndir` instead of `n_out`); that case does not occur in this code base and is
noted under "Later".

## Steps

Each step builds, passes the full suite, and can be committed on its own. Steps 1–3
add generic building blocks without changing any result; step 4 switches `forward`
over; step 5 removes the caller-supplied buffers; step 6 tidies up.

### Step 1: a transposed linear map in the AD package (`forward_ad.fypp`) (done, `ebd361e`)

The backward sweep applies `Wᵀ` to an adjoint vector. On a dual adjoint that has to be
done lane by lane, the way `affine` and `linmap` do it for `W`. This is general linear
algebra, not network code, so it belongs next to `linmap`.

```fortran
  ! ad_kernels: the real kernel
  pure subroutine linmap_t_r(w, x, y)
  !! y(1:n_in) = W^T x(1:n_out) for W of shape (n_out, n_in). `x` and `y` must
  !! not alias. Column at a time: w(:, j) is contiguous.
      real(wp), intent(in), contiguous :: w(:, :), x(:)
      real(wp), intent(out), contiguous :: y(:)
      integer :: j

      do j = 1, size(w, 2)
          y(j) = dot_product(w(:, j), x(1:size(w, 1)))
      end do
  end subroutine

  ! every dual level: unwinds to the level below, like linmap_d
  pure subroutine linmap_t_d(w, x, y)
      real(wp), intent(in) :: w(:, :)
      type(${T}$), intent(in) :: x(:)
      type(${T}$), intent(out) :: y(:)
      integer :: i

      call linmap_t(w, x%v, y%v)
      do i = 1, ndir
          call linmap_t(w, x%d(i), y%d(i))
      end do
  end subroutine
```

`linmap_t` is added to the public generic list of every level, like `linmap`.

**Tests:** in `test_nn_linear.f90` through step 2, which uses it; on its own, the real
kernel against `matmul(transpose(w), x)` and the dual one lane by lane against the
real one.

### Step 2: the linear layer's backward pass on every type (`linear.fypp`) (done, `1d02549`)

`backward` becomes generic over `ALL_TYPES`, like `forward`, and calls `linmap_t`:

```fortran
#:for SFX, TSPEC in ALL_TYPES
  pure subroutine linear_backward_${SFX}$(self, gy, gx)
    !! Backpropagation through the layer, `gx(1:n_in) = W^T gy(1:n_out)`: if
    !! `gy` is d s / d y for some scalar s, `gx` is d s / d x. The bias does
    !! not enter.
    class(linear_t), intent(in) :: self
    ${TSPEC}$, intent(in) :: gy(:)
    ${TSPEC}$, intent(out) :: gx(:)

    call linmap_t(self%w, gy(1:self%n_out), gx(1:self%n_in))
  end subroutine
#:endfor
```

The `backward` binding becomes a generic over the `backward_${SFX}$` specifics, and
the module header's "`backward` is real only" goes.

**Tests** (`test_nn_linear.f90`): the existing real tests stay. New: on `dual1_n8`,
the value lane equals the real result exactly, and a seeded direction gives
`Wᵀ` applied to that direction (`backward` is linear, so its tangent is `Wᵀ` of the
tangent).

### Step 3: activation derivatives on every type (`activation.fypp`) (done, `8c014e9`)

`apply_act_with_deriv` becomes generic over `ALL_TYPES`, declared with
`ad_interface`. Its body is the current one with `${TSPEC}$` in place of `real(wp)`:
`*_vd` already exists for every type, so nothing else changes.

**Tests** (`test_nn_activation.f90`): the real tests stay. New: on `dual1_n8`, `x`
comes out as `apply_act` on `dual1_n8` gives it, and `dx%d(1)` is the second
derivative (`s(1 - s)`, `0.5*b/r**3`), the same property `vd-on-duals-carries-the-
second-derivative` checks for `*_vd`.

### Step 4: one `forward`, built on `value_and_jacobian` (`mlp.fypp`) (done, `fe596e8`)

This is the step that changes the module's shape and its results.

**The sweep, written once.** `sweep_${SFX}$` is today's layer-by-layer loop, with an
optional derivative buffer: when it is present, the activation goes through
`apply_act_with_deriv` and its `σ'(z)` is stored, back to back per layer.

```fortran
#:for SFX, TSPEC in ALL_TYPES
  subroutine sweep_${SFX}$(self, x, y, dbuf)
    !! The layers in order: affine map, then activation. With `dbuf`, each
    !! layer's activation derivative is kept there for a backward sweep.
    class(mlp_t), intent(in) :: self
    ${TSPEC}$, intent(in) :: x(:)
    ${TSPEC}$, intent(out) :: y(:)
    ${TSPEC}$, intent(out), optional :: dbuf(:)
    ${TSPEC}$ :: xbuf(self%n_max), ybuf(self%n_max)
    integer :: i, k, n_in, n_out

    associate (l => self%layers)
      xbuf(1:l(1)%n_in) = x(1:l(1)%n_in)
      k = 0
      do i = 1, size(l)
        n_in = l(i)%n_in
        n_out = l(i)%n_out
        call l(i)%forward(xbuf(1:n_in), ybuf(1:n_out))
        if (present(dbuf)) then
          call apply_act_with_deriv(ybuf(1:n_out), self%act(i), dbuf(k+1:k+n_out))
          k = k + n_out
        else
          call apply_act(ybuf(1:n_out), self%act(i))
        end if
        if (i < size(l)) xbuf(1:n_out) = ybuf(1:n_out)
      end do
      y(1:n_out) = ybuf(1:n_out)
    end associate
  end subroutine
#:endfor
```

**The Jacobian, on every type.**

```fortran
#:for SFX, TSPEC in ALL_TYPES
  subroutine value_and_jacobian_${SFX}$(self, x, y, jac)
    !! The net's output and its Jacobian jac(j, i) = d y(j) / d x(i), from one
    !! forward sweep and one backward sweep per output. On a dual type the
    !! Jacobian carries its own derivatives, which the derivative rule one
    !! level up turns into higher derivatives of the output.
    class(mlp_t), intent(in) :: self
    ${TSPEC}$, intent(in) :: x(:)
    ${TSPEC}$, intent(out) :: y(:), jac(:, :)
    ${TSPEC}$ :: dbuf(self%n_act), gbuf(self%n_max), hbuf(self%n_max)
    integer :: i, j, k, n_in, n_out

    call sweep_${SFX}$(self, x, y, dbuf)

    associate (l => self%layers)
      do j = 1, self%n_out()
        ! d y(j) / d(output of the last layer) is the unit vector e_j
        gbuf(1:self%n_out()) = 0.0_wp
        gbuf(j) = 1.0_wp
        k = self%n_act
        do i = size(l), 1, -1
          n_in = l(i)%n_in
          n_out = l(i)%n_out
          k = k - n_out
          gbuf(1:n_out) = gbuf(1:n_out)*dbuf(k+1:k+n_out)
          call l(i)%backward(gbuf(1:n_out), hbuf(1:n_in))
          gbuf(1:n_in) = hbuf(1:n_in)
        end do
        jac(j, 1:self%n_in()) = gbuf(1:self%n_in())
      end do
    end associate
  end subroutine
#:endfor
```

**`forward`.** On `real(wp)` it is the sweep. On every dual type it is the rule:

```fortran
  subroutine mlp_forward_real(self, x, y)
    class(mlp_t), intent(in) :: self
    real(wp), intent(in) :: x(:)
    real(wp), intent(out) :: y(:)

    ! (shape guard)
    call sweep_real(self, x, y)
  end subroutine

#:for T, k, N in AD_TYPES
#:set B = "real(wp)" if k == 1 else "type({})".format(dual_name(k - 1, N))
  subroutine mlp_forward_${T}$(self, x, y)
    !! The derivative rule of the whole net, after the shape guard.
    class(mlp_t), intent(in) :: self
    type(${T}$), intent(in) :: x(:)
    type(${T}$), intent(out) :: y(:)

    ! (shape guard)
    call rule_${T}$(self, x, y, self%n_in(), self%n_out())
  end subroutine

  subroutine rule_${T}$(self, x, y, n_in, n_out)
    !! Value and Jacobian one level down, then
    !! y(j)%d(k) = sum_i jac(j, i) * x(i)%d(k). The sizes come in as
    !! arguments so that the work arrays are exactly n_out x n_in.
    class(mlp_t), intent(in) :: self
    type(${T}$), intent(in) :: x(:)
    type(${T}$), intent(out) :: y(:)
    integer, intent(in) :: n_in, n_out
    ${B}$ :: yv(n_out), jac(n_out, n_in)
    integer :: i, j, k

    call value_and_jacobian(self, x(1:n_in)%v, yv, jac)
    do j = 1, n_out
      y(j)%v = yv(j)
      do k = 1, size(y(j)%d)
        y(j)%d(k) = 0.0_wp
        do i = 1, n_in
          y(j)%d(k) = y(j)%d(k) + jac(j, i)*x(i)%d(k)
        end do
      end do
    end do
  end subroutine
#:endfor
```

`value_and_jacobian` and `sweep` are private generics over their specifics, so
`value_and_jacobian(self, x%v, ...)` resolves to the level below, as `*_vd` does for
the activations. The bindings collapse to one `forward` generic; `propagate`,
`mlp_forward_rule_*`, `DUAL1`, `value_and_grad` and `check_ready_grad` are deleted.

In this step `forward` still takes `xbuf, ybuf` and ignores them, so no caller
changes yet; step 5 removes them.

`rule_${T}$` exists only to size `jac` as `n_out × n_in`: the sizes cannot be taken
from `self` in a specification expression before the guard has checked that the net
is built. An `n_max × n_max` block would be 16384 entries for the default PANN, about
130 KB of reals at first order and 1.2 MB of `dual1_n8` at second order.

**Results.**
- `real` signal: unchanged, bit for bit.
- `dual1_n8` on the PANN: the same arithmetic as the current rule, so `response` and
  slot 2 of `vuel_dump` should be bit-identical or differ at rounding level only (the
  backward sweep now starts from `e_j` through `dbuf` of the output layer, a
  multiplication by 1).
- `dual2_n8`: now forward-over-reverse instead of the layer-by-layer pass. `c0`,
  `nn_zero`, `nn_zero_gradient` change at rounding level, and with `c0` the wave
  speed, so `dtimeStable` of slot 2 changes at rounding level too.

**Tests** (`test_nn_mlp.f90`):
- Stay, now exercising the new path: `forward-matches-the-reference` (real),
  `forward-derivatives-match-the-reference` (`dual2_n8`, NumPy first and second
  derivatives), `one-pass-gradient-matches-the-reference` and
  `one-pass-hessian-matches-the-reference`, `a-linear-net-is-the-matrix-product`,
  `a-one-layer-net-is-the-layer`.
- Removed: everything that calls `propagate` or `value_and_grad` (the
  `value-and-grad-*` and `dual1-rule-*` tests).
- New, for a net with several outputs (2 → 3 → 2, squareplus), against closed forms
  computed in the test, not by the implementation:
  - first derivatives: `ad_jacobian` of `forward` on `dual1_n8` equals
    `W2 diag(s'(z)) W1`;
  - second derivatives: along a direction `d`, `forward` on `dual2_n8` gives
    `y''_j = sum_h W2(j,h) s''(z_h) (W1 d)_h**2`;
  - arbitrary, non-identity tangents in all 8 directions on `dual1_n8` give
    `J` times the tangent matrix.

**PANN tests:** must pass unchanged at their tolerances; the load-time ones
(`normalizer-terms`, `initial-stiffness`, `initial-section-stiffness`) now run through
the second-order rule.

**Benchmark** (`bench_pann`): the rows become `value only, real`, `gradient,
dual1_n8`, `hessian, dual2_n8` (new, to show the second-order gain, expected roughly
3x by lane count) and `material%response`. The `propagate` and `value_and_grad` rows
go.

### Step 5: no caller-supplied buffers (`mlp.fypp`, `pann.fypp`, tests, bench) (done, `e7bcfb7`)

After step 4 the dual paths size their own work arrays, and the caller's `xbuf, ybuf`
are only used by the real sweep. `forward` becomes `forward(x, y)`; the sweep's
buffers are automatic arrays, as the rule's already are.

The reason the buffers were caller-supplied still holds with automatic arrays: they
are per call and on the stack, so they are thread-safe under Abaqus/Explicit and need
no heap allocation. The stack use per call is `2*n_max` values of the signal type for
the real sweep and, for the rule on level `k`, about
`4*n_max + n_act + n_out*(n_in + 1)` values of the level below: for the default PANN
(`n_max = 128`, `n_act = 257`, `n_in = 8`, `n_out = 1`) under 7 KB of reals at first
order and under 60 KB of `dual1_n8` at second order.

Callers that change:
- `pann.fypp`: `potential_${T}$` loses `xbuf, ybuf`; `response` and
  `init_normalization` lose their buffer declarations.
- `test_material_pann_nd_gl_eps_to_nd_pot.f90`: the `eval` helper.
- `test_nn_mlp.f90`: every `forward` call; `forward-stays-within-n-max` goes, since
  there is no caller buffer left to stay within.
- `bench_pann.f90`: every `forward` call.

`check_ready` keeps only the shape checks (built net, `x` and `y` long enough).
`n_max` and `n_act` stay as components, but only the module uses them.

**Results:** none; byte-identical to step 4.

### Step 6: tidy-up (done, `a5f7e50`)

- `mlp.fypp` header: describe the one `forward` and the rule, the stack use, and why
  there are no caller buffers.
- `nn_linear` and `nn_activation` headers: `backward` and `apply_act_with_deriv` are
  no longer real only.
- `shell4-vuel-efficiency.md`: "Where the time goes", and the Done entry for the
  analytical gradient (`forward` on every dual order; no `propagate`).
- `pann-analytic-gradient.md`: a note at the top that its `propagate` and
  `value_and_grad` are superseded by this plan.

## Verification

| step | output change | check |
|---|---|---|
| 1 | none | `just clean`, full `just test` |
| 2 | none | full `just test` |
| 3 | none | full `just test` |
| 4 | PANN: rounding level at first and second order, including `dtimeStable` | full `just test`, `vuel_dump` against HEAD, `bench_pann`, element timing |
| 5 | none | full `just test`, `vuel_dump` byte-identical to step 4 |
| 6 | none | build, `vuel_dump` byte-identical to step 4 |

Run `just clean` before every step: each changes a module interface.

## Outcome

- **Results.** Slot 1 and the mass output of `vuel_dump` are byte-identical. Slot 2
  differs at rounding level only, at most 2e-13 absolute in `rhs`. Step 5 is
  byte-identical to step 4, as planned.
- **Second order.** `bench_pann` gives the Hessian on `dual2_n8` at 80 µs, against
  188 µs for the layer-by-layer pass: 2.35x, below the roughly 3x expected from the
  lane count. The Hessian runs once, at load time.
- **First order.** Unchanged, as planned: the gradient on `dual1_n8` stays at about 3
  plain evaluations, more than the expected 2. The cause was the backward sweep's
  `linmap_t`; `linear-backward-transpose.md` (item 11 of
  `shell4-vuel-efficiency.md`) brought it to 2, and the Hessian to 47.5 µs.
- **Tests.** The suite has 87 tests, all passing.

## Later

- **Nets with one output.** The general rule loops over the outputs and keeps a
  Jacobian block; for `n_out = 1` that is a single sweep and a gradient vector, which
  could get its own specialised path if profiling shows the loop overhead matters.
- **Many outputs, few directions.** When `n_out` exceeds the number of derivative
  directions, forward mode (pushing the tangents through the layers) is the cheaper
  strategy. The choice could be made once at `init`.
- **One backward sweep for all outputs.** The `n_out` backward sweeps can run as one
  sweep on an `n_max × n_out` block of adjoints, turning `n_out` matrix-vector
  products per layer into one matrix-matrix product.
