# nn_linear: a backward pass as fast as the forward pass

Plan for item 11 of `shell4-vuel-efficiency.md`. The net's gradient costs about 3
plain evaluations instead of about 2, because the linear layer's backward map is
almost 3 times slower than its forward map. The fix stores `Wᵀ` next to `W` at load
time, so that `backward` runs the same kernel as `forward`. It changes no compiler
flags, since Abaqus fixes those.

**Status: done** (`07b1c04`, `cb8ed46`, `1cba341`); measured outcome under "Outcome".

## The cause, measured

A throwaway harness timed the kernels on the default PANN's 128×128 hidden layer, with
the Abaqus flags from the `justfile` (best of 3, 200 000 calls):

| kernel | ns per call |
|---|---|
| `linmap(w, x, y)`, `W x`, axpy over the columns of `w` | 1460 |
| `linmap_t(w, x, y)`, `Wᵀ x`, one `dot_product` per column (today's `backward`) | 4075 |
| the same with 4 partial sums in the source | 4165 |
| the same with 8 partial sums in the source | 3345 |
| `linmap(wt, x, y)`, `Wᵀ x` from a stored transpose | 1460 |
| `squareplus` on 128 values | 195 |
| `squareplus` with its derivative on 128 values | 300 |

- The axpy form `y(:) = y(:) + w(:, j)*x(j)` vectorizes over `y` without reordering
  any sum. A `dot_product` is a reduction, and under `/fp:precise` it is summed in
  order, one element at a time.
- Partial sums written in the source barely help (8 sums: 3345 ns). Only the stored
  transpose matches the forward map.
- The activation derivative adds about 100 ns per layer, which is not the gap.

For the PANN gradient, the 128×128 backward map accounts for about 2.6 of its 8.0 µs.
With the stored transpose, the gradient should drop to about 5.4 µs, about 2 plain
evaluations. That is about 13 µs off the 42 µs PANN element call. The Hessian also
gains, because its backward sweep on `dual1_n8` unwinds to the same real kernel, lane
by lane.

## Why the results should not change

`linmap(wt, x, y)` computes `y(j) = sum_i wt(j, i) x(i)` by adding the `i` terms to
`y(j)` in order `i = 1, 2, ...`, starting from zero. Under `/fp:precise`,
`dot_product(w(:, j), x)` adds the same products in the same order. With
`wt(j, i) = w(i, j)` exactly, the two are expected to be bit-identical. Step 2 checks
this; a rounding-level difference would also be acceptable.

## Memory

One extra copy of each weight matrix per layer: `n_in*n_out` reals. For the default
PANN (8 → 128 → 128 → 1) that is 17 536 reals, about 140 KB per material slot,
allocated once at load time. It is read-only afterwards, so it is thread-safe.
`linear_t%w` is written only in `linear_init`, so the copy cannot go out of step with
`w`.

## Steps

Each step builds, passes the full suite, and can be committed on its own. Run
`just clean` before steps 1 and 3, which change module interfaces.

### Step 1: store the transpose (`linear.fypp`) (done, `07b1c04`)

Add a component and fill it in `linear_init`, with explicit allocation because
`transpose` into an unallocated array would go through `for_realloc_lhs`:

```fortran
    real(wp), allocatable :: wt(:, :)
      !! `(n_in, n_out)`, `transpose(w)`, filled by `init`. `backward` applies
      !! it with the same column-wise kernel `forward` uses for `w`.
...
    allocate (self%wt(self%n_in, self%n_out))
    self%wt(:, :) = transpose(w)
```

`backward` still uses `linmap_t`, so no result changes.

**Tests** (`test_nn_linear.f90`): `init` stores `wt` with shape `(n_in, n_out)`, equal
to `transpose(w)`; a rejected layer keeps no `wt`.

### Step 2: `backward` through the stored transpose (`linear.fypp`) (done, `cb8ed46`)

```fortran
    call linmap(self%wt, gy(1:self%n_out), gx(1:self%n_in))
```

`linmap` already exists for every signal type. The module header changes: `backward`
is `Wᵀ gy` through `linmap` on the stored transpose.

**Checks:**
- Full `just test`. The existing backward tests (real, adjoint identity, dual) cover
  the new path unchanged.
- `vuel_dump` against HEAD: expected byte-identical for both slots (see above).
- `bench_pann`: gradient expected to drop from about 8.0 to about 5.4 µs, and the
  Hessian below 80 µs. Element timing: the PANN call from about 42 to about 29 µs.

### Step 3: remove `linmap_t` (`forward_ad.fypp`, tests) (done, `1cba341`)

Nothing calls it any more.
- `forward_ad.fypp`: `linmap_t_r`, `linmap_t_d`, their interfaces, and `linmap_t` in
  the public lists and in the comments that name it.
- `test_nn_linear.f90`: `linmap-t-matches-transposed-matmul` and
  `linmap-t-dual-is-the-real-map-per-lane`, and `linmap_t` in the `use` list.

**Results:** none; byte-identical to step 2.

### Step 4: docs (done)

- `shell4-vuel-efficiency.md`: item 11 moves to Done with the measured times; update
  "Where the time goes" and the Done entry that names `linmap_t`.
- `mlp-simplification.md`: the Outcome's first-order bullet points to item 11 as
  resolved.

## Verification

| step | output change | check |
|---|---|---|
| 1 | none | `just clean`, full `just test` |
| 2 | none expected (byte-identical) | full `just test`, `vuel_dump` against HEAD, `bench_pann`, element timing |
| 3 | none | `just clean`, full `just test`, `vuel_dump` byte-identical to step 2 |
| 4 | none | – |

## Outcome

| | before | after |
|---|---|---|
| gradient, `dual1_n8` (`bench_pann`) | 8.0 µs, 3.02 plain evaluations | 5.05 µs, 2.02 |
| `material%response` | 8.3 µs | 5.2 µs |
| Hessian, `dual2_n8` | 81.5 µs | 47.5 µs |
| PANN element call (136 elements, 200 calls) | 41.4 µs | 27.0 µs |
| linear element call | 0.66 µs | 0.66 µs |

- `vuel_dump` is byte-identical after every step, as expected.
- The Hessian gained more than the gradient (1.7x against 1.6x), because its backward
  sweep on `dual1_n8` runs the faster kernel once per lane.
- The suite has 86 tests, all passing: one added in step 1, two removed in step 3.
