# PANN: analytical gradient of the net instead of forward-mode AD

> **Superseded in part by `mlp-simplification.md`.** Steps 1–6 below were done as
> written, but the `nn_mlp` layout they describe has since changed: `propagate`,
> `mlp_forward_rule_*`, the public `value_and_grad` and the caller-supplied buffers
> are gone. `mlp_t%forward(x, y)` now applies the analytical derivative at every
> dual order and for any number of outputs. Read the code snippets below as the
> history of how that came about, not as the current interface.

The PANN section law spends almost all of the element's time in one place: the
gradient of the net inside `response`. This note plans replacing the layer-by-layer
forward-mode propagation through the net with a hand-written backward pass, in small
steps that can each be built, tested and committed on their own.

The backward pass is built into the forward AD framework as a custom derivative rule
for the whole net, the way `squareplus` already has an analytical rule: for a
first-order dual signal, `mlp_forward` computes the net's gradient analytically and
forms the output's derivative directions from it. Everything around the net stays on
dual numbers, so the chain rule through the encoding and the normalization stays
automatic.

Files touched: `src/nn/activation.fypp`, `src/nn/linear.fypp`, `src/nn/mlp.fypp`,
their tests, and `example/bench_pann.f90`. `src/material/pann.fypp` is not changed.

## Why

Measured on the default PANN (8 → 128 → 128 → 1, squareplus), see
`shell4-vuel-efficiency.md`:

| | time |
|---|---|
| PANN element call (5 integration points) | about 104 µs |
| one `material%response` | 20.6 µs |
| one plain evaluation of the net (`real`) | 2.25 µs |

`response` is 99 % of the element call. It takes the gradient by pushing `dual1_n8`
numbers through the net, so every layer does 9 matrix-vector products: the value and
8 tangent directions. `affine` already unwinds the dual signal to 9 contiguous real
matvecs, and the measured ratio of 9.2 is close to that ideal, so forward mode itself
has no fat left to trim. **A faster linear layer in forward mode does not help.** The
cost is the 8 directions.

The net has a single output, the potential. One backward sweep gives the whole
gradient for about the cost of one more forward pass:

```text
forward   z1 = W1 x + b1      a1 = σ(z1)      keep σ'(z1)
          z2 = W2 a1 + b2     a2 = σ(z2)      keep σ'(z2)
          y  = W3 a2 + b3                     (σ' = 1, linear output)

backward  ȳ  = 1
          g3 = ȳ ⊙ 1                 x̄3 = W3ᵀ g3
          g2 = x̄3 ⊙ σ'(z2)           x̄2 = W2ᵀ g2
          g1 = x̄2 ⊙ σ'(z1)           ∇x y = W1ᵀ g1
```

Multiply-adds: the forward pass is about 17.5k, almost all `W2` (128 × 128). The
backward pass adds `W2ᵀ g2` (16.4k) and `W1ᵀ g1` (1k). So by operation count the
gradient costs about 2 plain evaluations instead of 9.

**Measured** after implementing it (`bench_pann`, the element harness): the gradient
costs about 3 plain evaluations, not 2. `response` went from 20.4 µs to 8.0 µs, and
the PANN element call from about 104 µs to about 42 µs, not the 5 µs and 25–30 µs the
operation count suggests. The extra cost has not been profiled; the likely places are
the per-column dot products in `linear_backward` and the extra division in the
squareplus derivative (see "Possible follow-ups").

### What stays on dual numbers
- `response` and `potential_${T}$` are unchanged. They keep seeding `dual1_n8`
  strains, encoding them, and normalizing and scaling the potential on dual numbers.
  Only the net in the middle is evaluated by the new rule.
- Second-order duals (`dual2_n8`, used at load time for the Hessian `c0`) keep the
  layer-by-layer propagation. A rule for them would need a Hessian-vector product,
  and they run once per analysis.
- The layer-by-layer propagation stays for every type, as the fallback for nets with
  more than one output and as the reference the tests compare against.

## Step 1: activation derivatives (`nn_activation`)

**What:** a real-only routine that applies an activation in place and also returns
its derivative at the input. Squareplus shares one `sqrt` between value and
derivative, and takes the same two branches as `squareplus_real`, so the value comes
out bit-identical and the derivative has no cancellation in the negative tail.

```fortran
  public :: apply_act_with_deriv

  pure subroutine apply_act_with_deriv(x, act, dx)
    !! Activation in place, and its derivative at the input, for the
    !! backward pass of mlp_t%value_and_grad. Real signal only.
    real(wp), intent(inout) :: x(:)    !! in: pre-activation z, out: σ(z)
    integer, intent(in) :: act
    real(wp), intent(out) :: dx(:)     !! σ'(z), same size as x

    select case (act)
    case (ACT_SOFTPLUS)
      dx = logistic(x)
      x = softplus(x)
    case (ACT_SQUAREPLUS)
      call squareplus_with_deriv(x, dx)
    case default
      ! ACT_LINEAR, and the unknown codes apply_act also treats as identity
      dx = 1.0_wp
    end select
  end subroutine

  elemental subroutine squareplus_with_deriv(x, dy)
    !! squareplus in place and its derivative 0.5*(1 + z/r), r = sqrt(z**2 + b).
    real(wp), intent(inout) :: x
    real(wp), intent(out) :: dy
    real(wp) :: r

    r = sqrt(x*x + SQUAREPLUS_B)
    if (x >= 0.0_wp) then
      dy = 0.5_wp*(1.0_wp + x/r)
      x = 0.5_wp*(x + r)
    else
      ! r + z = b/(r - z), as in squareplus_real, so neither the value nor
      ! the derivative cancels once z**2 dominates b
      dy = 0.5_wp*SQUAREPLUS_B/((r - x)*r)
      x = 0.5_wp*SQUAREPLUS_B/(r - x)
    end if
  end subroutine

  elemental function logistic(x) result(y)
    !! d softplus / dx, without overflow in either tail.
    real(wp), intent(in) :: x
    real(wp) :: y
    real(wp) :: e

    if (x >= 0.0_wp) then
      y = 1.0_wp/(1.0_wp + exp(-x))
    else
      e = exp(x)
      y = e/(1.0_wp + e)
    end if
  end function
```

**Tests** (`test_nn_activation.f90`). That module takes its references from closed
forms, never from the implementation, so the derivative tests follow suit:
- the value equals `apply_act` exactly (`thr=0`) for each code, on points in both
  tails and around zero;
- the derivative against the closed form, `1/(1 + exp(-x))` and
  `0.5*(1 + x/sqrt(x**2 + b))`, to the module's `RTOL` (1e-13 relative);
- the tails: `softplus'` stays a finite number in [0, 1] at ±800, and `squareplus'`
  at `x = -1e8` matches the cancellation-free `0.5*b/(r*(r - x))`;
- as a cross-check, the derivative equals the one the dual path carries (`seed_jet`
  and `apply_act` on `dual2_n8`) to `RTOL`;
- `ACT_LINEAR` gives `dx = 1` and leaves `x` alone.

## Step 2: linear-layer backward pass (`nn_linear`)

**What:** `x̄ = Wᵀ ȳ`. `W` is stored `(n_out, n_in)`, so each entry of `x̄` is a dot
product with one contiguous column. Real only.

```fortran
  type :: linear_t
    ...
  contains
    ...
    procedure, pass(self) :: backward => linear_backward
  end type

  pure subroutine linear_backward(self, gy, gx)
    !! gx(1:n_in) = W^T gy(1:n_out): the gradient with respect to the layer
    !! input of a scalar whose gradient with respect to the layer output is
    !! gy. The bias does not enter. Reads only gy(1:n_out) and defines only
    !! gx(1:n_in), like forward.
    class(linear_t), intent(in) :: self
    real(wp), intent(in) :: gy(:)
    real(wp), intent(out) :: gx(:)
    integer :: j

    ! Column at a time: w(:, j) is contiguous, so each dot product
    ! vectorises.
    do j = 1, self%n_in
      gx(j) = dot_product(self%w(:, j), gy(1:self%n_out))
    end do
  end subroutine
```

**Tests** (`test_nn_linear.f90`):
- `backward` matches `matmul(transpose(w), gy)` for a non-square layer;
- the adjoint identity `dot_product(gy, W x) = dot_product(backward(gy), x)` for
  random `x`, `gy`, which catches a transposed index without a hand-made reference;
- it writes nothing beyond `gx(1:n_in)` (as `forward-writes-only-n-out` does for
  `forward`).

## Step 3: value and gradient of a single-output MLP (`nn_mlp`)

**What:** one forward sweep that keeps `σ'(z)` of every layer, then one backward sweep.
The derivatives go into a third caller-supplied buffer `dbuf`, so the routine still
allocates nothing (the same thread-safety argument as `forward`). Its length is the
total width of all layers, which `init` records.

This step also gives the layer-by-layer pass its own generic binding, `propagate`,
for every type. It binds the same procedures as `forward` does today, so nothing
changes yet. It is here rather than in step 4 because the dual-path test below needs
a reference that stays layer by layer once step 4 reroutes `forward`; written against
`propagate`, that test does not have to be changed again.

```fortran
  type :: mlp_t
    ...
    integer :: n_act = 0
      !! Length of the derivative buffer value_and_grad needs: the summed
      !! output widths of all layers.
  contains
    ...
#:for SFX, _ in ALL_TYPES
    procedure, pass(self) :: propagate_${SFX}$ => mlp_forward_${SFX}$
    procedure, pass(self) :: forward_${SFX}$ => mlp_forward_${SFX}$
#:endfor
    generic :: forward => ${", ".join("forward_" + S for S, _ in ALL_TYPES)}$
    generic :: propagate => ${", ".join("propagate_" + S for S, _ in ALL_TYPES)}$
      !! The net layer by layer, on any signal type.
    procedure, pass(self) :: value_and_grad => mlp_value_and_grad
  end type

  ! in mlp_init, next to n_max:
    self%n_act = sum(layers%n_out)

  subroutine mlp_value_and_grad(self, x, y, g, xbuf, ybuf, dbuf)
    !! Value and input gradient of a net with one output, by one forward and
    !! one backward sweep. Real signal only. xbuf and ybuf hold n_max entries,
    !! dbuf n_act.
    class(mlp_t), intent(in) :: self
    real(wp), intent(in) :: x(:)
    real(wp), intent(out) :: y, g(:)
    real(wp), intent(inout) :: xbuf(:), ybuf(:), dbuf(:)

    integer :: i, k, n_layers, n_out
    logical :: ok

    ! the guard of forward, plus n_out() == 1 and size(dbuf) >= n_act
    call check_ready_grad(self, size(x), size(g), size(xbuf), size(ybuf), &
                          size(dbuf), ok)
    if (.not. ok) then
      y = 0.0_wp
      g = 0.0_wp
      return
    end if

    n_layers = size(self%layers)
    associate (l => self%layers)
      ! forward: sigma'(z) of every layer, back to back in dbuf
      xbuf(1:l(1)%n_in) = x(1:l(1)%n_in)
      k = 0
      do i = 1, n_layers
        n_out = l(i)%n_out
        call l(i)%forward(xbuf(1:l(i)%n_in), ybuf(1:n_out))
        call apply_act_with_deriv(ybuf(1:n_out), self%act(i), dbuf(k+1:k+n_out))
        k = k + n_out
        if (i < n_layers) xbuf(1:n_out) = ybuf(1:n_out)
      end do
      y = ybuf(1)

      ! backward: ybuf holds d y / d(layer output), xbuf d y / d(layer input)
      ybuf(1) = 1.0_wp
      do i = n_layers, 1, -1
        n_out = l(i)%n_out
        k = k - n_out
        ybuf(1:n_out) = ybuf(1:n_out)*dbuf(k+1:k+n_out)
        call l(i)%backward(ybuf(1:n_out), xbuf(1:l(i)%n_in))
        if (i > 1) ybuf(1:l(i)%n_in) = xbuf(1:l(i)%n_in)
      end do
      g(1:l(1)%n_in) = xbuf(1:l(1)%n_in)
    end associate
  end subroutine
```

`check_ready_grad` is `check_ready` with the two extra conditions. Like `check_ready`,
it must not `stop` (Abaqus runtime), so a failed check returns zeros.

`mlp.fypp` also needs `apply_act_with_deriv` in its `use nn_activation` list.

**Tests** (`test_nn_mlp.f90`), on the nets the suite already builds:
- `y` equals `forward` on a `real` signal exactly;
- `g` against the NumPy derivatives the dual tests are pinned to (`D1_REF`);
- `g` equals `ad_grad` of `propagate` on a seeded `dual1_n8` signal to the suite's
  `RTOL`, for both activations and at two inputs;
- a net whose output width is not 1 is rejected with zeros;
- `n_act` is the summed layer width, and the routine stays within `n_max` and `n_act`
  (as `forward-stays-within-n-max`).

**Benchmark** (`example/bench_pann.f90`): a row `gradient, value_and_grad` next to
`gradient, 1 x dual1_n8`, so the gain over forward mode is measured before the
dual path switches over.

## Step 4: a derivative rule for the whole net in `mlp_forward` (`nn_mlp`)

**What:** for first-order dual types, `forward` treats the net as one operation with a
known derivative, the same idea as the analytical rule in `squareplus`. The net has
one output, so its derivative is the gradient, and the rule is

```text
y.v    = nn(x.v)
y.d(k) = ∇nn(x.v) · x.d(:, k)        for each derivative direction k
```

`∇nn(x.v)` comes from `value_and_grad` (step 3) on the real values, at about 3 plain
evaluations as measured. The directions then cost one dot product of length `n_in`
each: 8 × 8 = 64 multiplies for the PANN. Nothing assumes the seeding is the
identity, so this is right for any tangents, including the curvature-scaled ones
`eps_nd` carries.

**Code changes in `mlp.fypp`:** `propagate` exists since step 3. For the first-order
dual types, `forward` now binds to the new rule instead; second-order duals and
`real` keep `forward = propagate`.

```fortran
#:set DUAL1 = [T for T, k, _ in AD_TYPES if k == 1]

  type :: mlp_t
    ...
  contains
    ...
#:for SFX, _ in ALL_TYPES
    procedure, pass(self) :: propagate_${SFX}$ => mlp_forward_${SFX}$
#:if SFX in DUAL1
    procedure, pass(self) :: forward_${SFX}$ => mlp_forward_rule_${SFX}$
#:else
    procedure, pass(self) :: forward_${SFX}$ => mlp_forward_${SFX}$
#:endif
#:endfor
    generic :: forward => ${", ".join("forward_" + S for S, _ in ALL_TYPES)}$
      !! The net on any signal type. First-order duals use the derivative
      !! rule of the whole net; everything else is `propagate`.
    generic :: propagate => ${", ".join("propagate_" + S for S, _ in ALL_TYPES)}$
      !! The net layer by layer, on any signal type.
  end type
```

The rule itself, one specific per first-order dual type:

```fortran
#:for T in DUAL1
  subroutine mlp_forward_rule_${T}$(self, x, y, xbuf, ybuf)
    !! First-order dual signal: the derivative directions go through the net
    !! as one product with its analytical gradient instead of through every
    !! layer. A net with more than one output falls back to the
    !! layer-by-layer propagation. Defines y(1:n_out).
    class(mlp_t), intent(in) :: self
    type(${T}$), intent(in) :: x(:)
    type(${T}$), intent(out) :: y(:)
    type(${T}$), intent(inout) :: xbuf(:), ybuf(:)

    ! Real work arrays the dual buffers cannot stand in for. Automatic, so
    ! they are per call and on the stack: still thread-safe, and still no
    ! heap allocation in the hot path. Sized by components, which are 0 on
    ! a net that was never built, so the declarations are safe before the
    ! guard below.
    real(wp) :: xv(self%n_max), g(self%n_max), nn
    real(wp) :: xr(self%n_max), yr(self%n_max), dr(self%n_act)
    integer :: k, n_in
    logical :: ok

    call check_ready(self, size(x), size(y), size(xbuf), size(ybuf), ok)
    if (.not. ok) then
      y = 0.0_wp
      return
    end if

    if (self%n_out() /= 1) then
      call mlp_forward_${T}$(self, x, y, xbuf, ybuf)
      return
    end if

    n_in = self%n_in()
    xv(1:n_in) = x(1:n_in)%v
    call self%value_and_grad(xv(1:n_in), nn, g(1:n_in), xr, yr, dr)

    y(1)%v = nn
    do k = 1, size(y(1)%d)
      y(1)%d(k) = dot_product(g(1:n_in), x(1:n_in)%d(k))
    end do
  end subroutine

#:endfor
```

The rule keeps `4*n_max + n_act` reals on the stack per call: real copies of the input
values (`xv`) and of the gradient (`g`), besides the two work buffers and `dr`. The
module header's "the forward pass allocates nothing" gets that qualification in
step 5.

**What does not change:** `pann.fypp`, `transform.fypp` and the AD package. `response`
still seeds `dual1_n8` strains and calls `potential`, which calls `self%net%forward`
on `dual1_n8` and now lands in the rule. The encoding, both normalization terms and
the `cs*t` scaling stay on dual numbers, so their chain rule stays automatic. At load
time, `init_normalization` calls `forward` on `dual2_n8`, which still propagates layer
by layer, so `nn_zero`, `nn_zero_gradient` and `c0` come out exactly as before.

**Tests** (`test_nn_mlp.f90`):
- the existing `forward-derivatives-match-the-reference` and
  `one-pass-gradient-matches-the-reference` now run through the rule and must pass
  unchanged;
- new: `forward` (rule) against `propagate` on `dual1_n8`, with **random, non-identity
  tangents**, to about 1e-12 relative, for both activations. This is the test that
  shows the rule is a true Jacobian-vector product and not only a gradient;
- new: on a net with two outputs, `forward` on `dual1_n8` equals `propagate` exactly
  (the fallback);
- the second-order tests (`one-pass-hessian-matches-the-reference`) are untouched,
  because `dual2_n8` does not use the rule.

**PANN tests** (`test_material_pann_nd_gl_eps_to_nd_pot.f90`): no new test is needed.
The NumPy references (`nondimensionalized-response`, `zero-strain-carries-no-stress`)
now exercise the rule end to end and must pass at their existing tolerance. The
load-time tests (`normalizer-terms`, `initial-stiffness`,
`initial-section-stiffness`) go through `dual2_n8` and are unaffected.

**Element check:**
- `vuel_dump` slot 1 byte-identical.
- Slot 2: `rhs`, `energy` and `svars` differ at rounding level only, because the sums
  run in a different order than in the layer-by-layer path. `dtimeStable` is
  byte-identical, because the wave speed comes from `c0`, which is still computed on
  `dual2_n8`.
- Timing: the existing `gradient, 1 x dual1_n8` and `material%response` rows of
  `bench_pann` now measure the rule, so they should drop to near the
  `value_and_grad` row from step 3 (measured: 7.7 and 8.0 µs against 7.2 µs). Time
  the element call with the harness described in `shell4-vuel-efficiency.md`
  (measured: about 42 µs per PANN element call).

## Step 5: tidy-up

- **`mlp.fypp` header:** "The forward pass allocates nothing" becomes: the forward
  pass allocates nothing on the heap; the first-order dual rule uses per-call stack
  arrays of `4*n_max + n_act` reals. The paragraph on the pass being "generated once
  per signal type from one body" now describes `propagate`, plus a paragraph on
  `forward` and the rule.
- **`bench_pann`:** relabel `gradient, 1 x dual1_n8` as the rule, and add a row for
  `propagate` on `dual1_n8`, so the layer-by-layer cost stays visible next to it. The
  longer labels need the label column widened (`a32` → `a36`) and the separator line
  lengthened to match. The header comment lists each row.
- **Module headers of `nn_linear` and `nn_activation`:** each gets a sentence on its
  real-only addition (`backward`, `apply_act_with_deriv`) and what it serves.
  `nn_linear`'s "nothing in this module counts derivative components" stays true.
- **`pann.fypp` needs no comment changes:** `response` ("the eight resultants come
  out of a single evaluation of the potential") and `potential_${T}$` ("written on
  dual numbers") describe the code correctly, since only the net inside changed.
- **Docs:** update `shell4-vuel-efficiency.md`: the "Where the time goes" table, and
  move the analytical gradient from "Not low-hanging" to Done.

`RESP`, `RESP_ORDER` and `AD_RESPONSE_ORDER` stay: `response` still declares its
seeds with them, and setting `AD_RESPONSE_ORDER = 2` still works, only without the
rule, since the rule covers first order.

## Step 6: one definition per activation (`nn_activation`, `forward_ad`) (done)

Done as planned; the deviations and the measured results are under 6c and
"Results". The full suite (88 tests) passes.

**Why:** after steps 1–5 the activations were spelled out in two packages:

| | value | derivative |
|---|---|---|
| `forward_ad.fypp`: `squareplus_d`, `softplus_d`, one per dual level | yes | yes, as an analytical chain rule |
| `activation.fypp`: `squareplus_real`, `softplus_real` | yes | – |
| `activation.fypp`: `squareplus_with_deriv`, `logistic` (step 1) | squareplus | yes |

Squareplus's value is written three times and its derivative twice, and the two
derivatives use different expressions: `y/r` in the AD package, `0.5*(1 + x/r)` in
`nn_activation`. Softplus's value has two different forms as well. The AD package's
`squareplus` and `softplus` have one user, `nn_activation`, which only wraps them.

**Idea:** the AD package's rule already does what the backward pass needs. At dual
level `k` it evaluates the value and the derivative on the components `x%v` (one level
down) and sets `y%d = f'(x%v) * x%d`. At level 1 the components are reals, so the
real value-and-derivative of step 1 is the base case of that rule. One template per
activation, written with generic operators, plus one generic chain-rule wrapper cover
every type. Both live in `nn_activation`, next to the network code, as the derivative
rule of the whole net does in `nn_mlp`. The AD package goes back to elementary
functions only, and `SQUAREPLUS_B`, a convention of the trained model, stays out of
it.

### 6a. One template per activation (`activation.fypp`)

A fypp macro holds the formulas once, with a switch for the derivative. The
expressions are the AD package's, which share work between value and derivative and
do not cancel in the tails:

```fortran
#:def SQUAREPLUS(x, y, dy=None)
    r = sqrt(${x}$*${x}$ + SQUAREPLUS_B)
    if (${x}$ >= 0.0_wp) then
      ${y}$ = 0.5_wp*(${x}$ + r)
    else
      ! (r - x)*(r + x) = b: the same value without the cancellation of x + r
      ! once x**2 dominates b
      ${y}$ = (0.5_wp*SQUAREPLUS_B)/(r - ${x}$)
    end if
#:if dy is not None
    ! 0.5*(1 + x/r) = y/r, which keeps the slope in the negative tail
    ${dy}$ = ${y}$/r
#:endif
#:enddef

#:def SOFTPLUS(x, y, dy=None)
    ! each branch exponentiates a non-positive number only
    if (${x}$ >= 0.0_wp) then
      e = exp(-${x}$)
      ${y}$ = ${x}$ + log(1.0_wp + e)
#:if dy is not None
      ${dy}$ = 1.0_wp/(1.0_wp + e)
#:endif
    else
      e = exp(${x}$)
      ${y}$ = log(1.0_wp + e)
#:if dy is not None
      ${dy}$ = e/(1.0_wp + e)
#:endif
    end if
#:enddef
```

It is instantiated twice per activation:

```fortran
  ! value only, for inference on reals
  elemental function squareplus_real(x) result(y)
    real(wp), intent(in) :: x
    real(wp) :: y
    real(wp) :: r
    @:SQUAREPLUS(x, y)
  end function

  ! value and derivative, for every type: on reals for the backward pass of
  ! value_and_grad, on a dual type for the chain rule one level up
#:for SFX, TSPEC in ALL_TYPES
  elemental subroutine squareplus_vd_${SFX}$(x, y, dy)
    ${TSPEC}$, intent(in) :: x
    ${TSPEC}$, intent(out) :: y, dy
    ${TSPEC}$ :: r
    @:SQUAREPLUS(x, y, dy)
  end subroutine
#:endfor
```

On a dual type, `squareplus_vd` runs on the generic dual operators, so its `dy`
carries the second derivative. That is what the chain rule at the next level needs,
exactly as `squareplus_d` computes it today with `${B}$` arithmetic. Softplus gets the
same pair, `softplus_real` and `softplus_vd_${SFX}$`. The generic `squareplus_vd` and
`softplus_vd` are declared with `ad_interface`.

### 6b. One chain rule for all dual levels (`activation.fypp`)

```fortran
#:for T, k, N in AD_TYPES
#:set B = "real(wp)" if k == 1 else "type({})".format(dual_name(k - 1, N))
  elemental function squareplus_${T}$(x) result(y)
    !! Chain rule with the analytical derivative, evaluated one level down.
    type(${T}$), intent(in) :: x
    type(${T}$) :: y
    ${B}$ :: yv, dyv

    call squareplus_vd(x%v, yv, dyv)
    y%v = yv
    y%d = dyv*x%d
  end function
#:endfor
```

`squareplus_vd(x%v, ...)` resolves to the specific of the level below: real for
`dual1_n8`, `dual1_n8` for `dual2_n8`, the same recursion the AD package uses today.
These replace the current `squareplus_${T}$`/`softplus_${T}$` wrappers that call
`ad_squareplus`/`ad_softplus`.

### 6c. Switch the users over (`activation.fypp`)

- `apply_act_with_deriv` calls `softplus_vd` and `squareplus_vd` on reals, in a loop
  over the elements with a scalar temporary: `*_vd` has separate `intent(in)` and
  `intent(out)` arguments, so it cannot overwrite `x` in place the way
  `squareplus_with_deriv` did.
- `squareplus_with_deriv` and `logistic` are removed; `logistic` also leaves the
  `public` list, and `softplus_vd`/`squareplus_vd` join it (declared with
  `ad_interface`).
- `apply_act` is unchanged: it still calls the generic `softplus`/`squareplus`.
- The module header lists the three forms each macro is expanded into: value only on
  reals, `*_vd` on every type, and the chain rule on dual types. The macros are
  muted, so they do not appear in the generated `.f90`; the header names
  `activation.fypp` as the place to find them.

### 6d. Strip the AD package (`forward_ad.fypp`)

- Remove `squareplus_d`, `softplus_d`, their `interface` blocks, the
  `public :: squareplus, softplus` line and the "machine learning activation
  functions" section.
- `nn_activation`'s `use forward_ad` no longer renames `softplus`/`squareplus`. It
  imports what the templates use on dual types: `sqrt`, `exp`, `log`,
  `operator(+)`, `operator(-)`, `operator(*)`, `operator(/)`, `operator(>=)`,
  `assignment(=)`, and the dual types.

### Results

- **Dual paths are bit-identical**, provided the templates keep the AD package's
  expressions in the same order. That covers the second-order load-time path (`c0`,
  `nn_zero`, `nn_zero_gradient`) and the value of the derivative rule.
- **The real derivative changes at rounding level.** The backward pass moves from
  `0.5*(1 + x/r)` to `y/r` for squareplus. Each derivative changes by about one unit
  in the last place, but `vuel_dump` measures the effect after the net, the element
  and the corotational transform: slot 2's `rhs` differs by at most 5e-14 absolute
  (up to 2e-11 relative, on small entries that come out of sums which largely cancel),
  `svars` by about 1e-11 relative, `energy` by about 1e-13 relative. That is the same
  size as the step 4 differences. `dtimeStable` stays identical, which confirms that
  the dual path `c0` comes from did not change.
- **Real softplus moves** from `max(x,0) + log(1 + exp(-|x|))` to the branch form, at
  rounding level. The default PANN uses squareplus and does not see it.

### Tests (`test_nn_activation.f90`)

- The dual tests (`softplus-dual-derivatives`, `squareplus-dual-derivatives`,
  `squareplus-dual-no-cancellation`, `dual-value-matches-real`) stay unchanged and now
  exercise the rule in `nn_activation`.
- The `with-deriv-*` tests keep their closed-form references; they keep calling
  `apply_act_with_deriv`, which is now built on `*_vd`.
- `with-deriv-values-match-apply-act` keeps `thr=0`: both paths now come from the same
  template.
- New: `squareplus_vd` and `softplus_vd` on `dual1_n8` carry the second derivative in
  `dy%d`, against `0.5*b/r**3` and `s*(1 - s)`. That is the property the dual
  instantiation adds, and what the second-order chain rule relies on.

### Checks

- `just clean`, then the full `just test`: 88 passed.
- `vuel_dump` against step 5: slot 1, mass and `dtimeStable` byte-identical; slot 2
  at rounding level only (see Results).
- `bench_pann`: all rows unchanged within noise (`material%response` 8.15 µs).
- The generated `activation.f90` keeps the macros' indentation and comments, so the
  expanded routines read like hand-written ones.

## Order and verification summary

| step | files | output change | check |
|---|---|---|---|
| 1 | `activation.fypp` | none (new routine) | `just test nn_activation` |
| 2 | `linear.fypp` | none (new routine) | `just test nn_linear` |
| 3 | `mlp.fypp`, `bench_pann.f90` | none (new routines, `propagate` binding) | `just clean`, `just test nn_mlp`, bench row |
| 4 | `mlp.fypp` | PANN: rounding level; linear and `dtimeStable` identical | `just clean`, full `just test`, `vuel_dump`, timing |
| 5 | `mlp.fypp`, `linear.fypp`, `activation.fypp`, `bench_pann.f90`, docs | none | `just clean`, full `just test`, `vuel_dump` identical to step 4 |
| 6 | `activation.fypp`, `forward_ad.fypp`, `test_nn_activation.f90` | PANN: rounding level (real derivative only); dual paths identical | `just clean`, full `just test`, `vuel_dump`, bench |

Steps 1–3 add code without using it, so they can land without touching any
simulation result. Step 4 changes output through one file. Step 6 is a
consolidation that changes output only at rounding level, through the real
squareplus derivative.

Each of steps 1–3 can be checked quickly with the test-drive filter for its own
suite. From step 3 on, run `just clean` first, because `mlp_t` gains a component and
bindings, and stale objects of dependent modules can otherwise pass a build that
should not. Steps 4–6 need the full suite, since the PANN tests exercise the rule
end to end.

## Possible follow-ups

- **Where the third plain evaluation goes.** `value_and_grad` measures about 3 plain
  evaluations against the 2 its operation count suggests. Profile before changing
  anything; the candidates are the per-column dot products in `linear_backward`
  (`W2ᵀ g2` is as large as the forward `W2` product) and the extra division in the
  squareplus derivative (`squareplus_vd`).
- **Skip linear layers in the backward sweep.** For `ACT_LINEAR` the derivative
  buffer holds ones, so `ybuf(1:n_out)*dbuf(...)` is a multiplication by 1. For the
  PANN that is only the 1-wide output layer, so the saving is tiny; it was left out
  to keep the sweep uniform.

