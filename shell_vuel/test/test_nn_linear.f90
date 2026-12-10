module test_nn_linear
  !! Unit tests for the affine layer in src/nn/linear.f90.
  !!
  !! The reference for the forward pass is `matmul(w, x) + b`: an
  !! independent expression of `y = W x + b` that the implementation's own
  !! hand-written loop cannot agree with by accident if it has an index
  !! swapped.
  use testdrive, only: new_unittest, unittest_type, error_type, check, test_failed
  use kinds, only: wp
  use forward_ad, only: dual1_n8, dual2_n8, assignment(=)
  use nn_linear, only: linear_t
  implicit none
  private
  public :: collect_nn_linear

  real(wp), parameter :: RTOL = 1.0e-13_wp

  ! A deliberately non-square reference layer, 2 -> 3: a square one would
  ! hide a transposed weight matrix.
  integer, parameter :: N_IN = 2, N_OUT = 3
  real(wp), parameter :: W_R(N_OUT, N_IN) = reshape( &
    [0.3_wp, 1.1_wp, -0.4_wp, &
     -0.7_wp, 0.25_wp, 0.9_wp], [N_OUT, N_IN])
  real(wp), parameter :: B_R(N_OUT) = [0.05_wp, -0.2_wp, 0.35_wp]
  real(wp), parameter :: X_R(N_IN) = [0.4_wp, -1.1_wp]

contains

  subroutine collect_nn_linear(testsuite)
    type(unittest_type), allocatable, intent(out) :: testsuite(:)

    testsuite = [ &
      new_unittest("init-takes-shapes-from-the-arrays", test_init_shapes), &
      new_unittest("init-without-a-bias", test_init_no_bias), &
      new_unittest("init-rejects-a-mismatched-bias", test_init_bias_mismatch), &
      new_unittest("init-rejects-empty-weights", test_init_empty), &
      new_unittest("init-stores-the-transpose", test_init_transpose), &
      new_unittest("forward-matches-matmul", test_forward_matmul), &
      new_unittest("forward-writes-only-n-out", test_forward_buffer), &
      new_unittest("forward-is-affine", test_forward_affine), &
      new_unittest("dual-value-matches-real", test_dual_value), &
      new_unittest("dual-jacobian-is-the-weight-matrix", test_dual_jacobian), &
      new_unittest("dual-second-derivative-vanishes", test_dual_second), &
      new_unittest("backward-matches-transposed-matmul", test_backward_matmul), &
      new_unittest("backward-is-the-adjoint-of-forward", test_backward_adjoint), &
      new_unittest("backward-writes-only-n-in", test_backward_buffer), &
      new_unittest("backward-dual-value-and-tangent", test_backward_dual) &
      ]
  end subroutine

  ! --- tests ------------------------------------------------------------

  subroutine test_init_shapes(error)
    !! n_in and n_out come from the weight matrix, and the bias is stored
    !! as given.
    type(error_type), allocatable, intent(out) :: error
    type(linear_t) :: lay
    integer :: i

    call make_layer(lay, error)
    if (allocated(error)) return

    call check(error, lay%n_in, N_IN, "n_in must be the second extent of w")
    if (allocated(error)) return
    call check(error, lay%n_out, N_OUT, "n_out must be the first extent of w")
    if (allocated(error)) return
    call check(error, allocated(lay%w), .true., "w was not stored")
    if (allocated(error)) return
    call check(error, allocated(lay%b), .true., "b was not stored")
    if (allocated(error)) return

    do i = 1, N_OUT
      call check(error, lay%b(i), B_R(i), "bias entry "//itoa(i), thr=0.0_wp)
      if (allocated(error)) return
    end do
  end subroutine

  subroutine test_init_no_bias(error)
    !! The exported output layer of the PANN carries no bias, so a layer
    !! built without one must behave as a layer of zero biases rather than
    !! leaving b unallocated for the forward pass to trip over.
    type(error_type), allocatable, intent(out) :: error
    type(linear_t) :: lay
    real(wp) :: y(N_OUT)
    character(len=:), allocatable :: msg
    logical :: ok
    integer :: i

    call lay%init(W_R, ok=ok, msg=msg)
    if (.not. ok) then
      call test_failed(error, "init without a bias failed: "//msg)
      return
    end if

    call check(error, allocated(lay%b), .true., "b must still be allocated")
    if (allocated(error)) return
    do i = 1, N_OUT
      call check(error, lay%b(i), 0.0_wp, "missing bias must be zero, entry "//itoa(i), &
                 thr=0.0_wp)
      if (allocated(error)) return
    end do

    call lay%forward(X_R, y)
    do i = 1, N_OUT
      call check(error, y(i), dot_product(W_R(i, :), X_R), &
                 "bias-free forward, component "//itoa(i), rel=.true., thr=RTOL)
      if (allocated(error)) return
    end do
  end subroutine

  subroutine test_init_bias_mismatch(error)
    !! The check that catches a transposed kernel. It has to fail loudly:
    !! silently keeping a half-built layer would put a wrong stress into the
    !! analysis instead of a message into the log.
    type(error_type), allocatable, intent(out) :: error
    type(linear_t) :: lay
    character(len=:), allocatable :: msg
    logical :: ok

    call lay%init(W_R, B_R(1:N_OUT - 1), ok, msg)

    call check(error, ok, .false., "a bias of the wrong length was accepted")
    if (allocated(error)) return
    call check(error, len(msg) > 0, .true., "a rejected init must say why")
    if (allocated(error)) return
    call check(error, lay%n_in, 0, "a rejected layer must be left unbuilt")
    if (allocated(error)) return
    call check(error, lay%n_out, 0, "a rejected layer must be left unbuilt")
    if (allocated(error)) return
    call check(error, allocated(lay%w), .false., "a rejected layer must not keep weights")
    if (allocated(error)) return
    call check(error, allocated(lay%wt), .false., "a rejected layer must not keep a transpose")
  end subroutine

  subroutine test_init_transpose(error)
    !! `wt` is `transpose(w)` exactly, with shape (n_in, n_out).
    type(error_type), allocatable, intent(out) :: error
    type(linear_t) :: lay
    integer :: i, j

    call make_layer(lay, error)
    if (allocated(error)) return

    call check(error, allocated(lay%wt), .true., "wt was not stored")
    if (allocated(error)) return
    call check(error, size(lay%wt, 1), N_IN, "wt must have n_in rows")
    if (allocated(error)) return
    call check(error, size(lay%wt, 2), N_OUT, "wt must have n_out columns")
    if (allocated(error)) return
    do j = 1, N_OUT
      do i = 1, N_IN
        call check(error, lay%wt(i, j), W_R(j, i), "wt("//itoa(i)//","//itoa(j)//")", &
                   thr=0.0_wp)
        if (allocated(error)) return
      end do
    end do
  end subroutine

  subroutine test_init_empty(error)
    !! A degenerate weight matrix, which is what a mis-read .npy tends to
    !! produce.
    type(error_type), allocatable, intent(out) :: error
    type(linear_t) :: lay
    real(wp), allocatable :: w0(:, :)
    character(len=:), allocatable :: msg
    logical :: ok

    allocate (w0(0, N_IN))
    call lay%init(w0, ok=ok, msg=msg)

    call check(error, ok, .false., "an empty weight matrix was accepted")
    if (allocated(error)) return
    call check(error, lay%n_out, 0, "a rejected layer must be left unbuilt")
  end subroutine

  subroutine test_forward_matmul(error)
    !! y = W x + b, term by term.
    type(error_type), allocatable, intent(out) :: error
    type(linear_t) :: lay
    real(wp) :: y(N_OUT), ref(N_OUT)
    integer :: i

    call make_layer(lay, error)
    if (allocated(error)) return

    call lay%forward(X_R, y)
    ref = matmul(W_R, X_R) + B_R

    do i = 1, N_OUT
      call check(error, y(i), ref(i), "component "//itoa(i), rel=.true., thr=RTOL)
      if (allocated(error)) return
    end do

    ! At zero input the layer is its bias -- the cheapest way to catch a
    ! bias that was added in the wrong place or twice.
    call lay%forward([0.0_wp, 0.0_wp], y)
    do i = 1, N_OUT
      call check(error, y(i), B_R(i), "zero input must return the bias, component "//itoa(i), &
                 thr=0.0_wp)
      if (allocated(error)) return
    end do
  end subroutine

  subroutine test_forward_buffer(error)
    !! nn_mlp calls forward on slices of an oversized rolling buffer, so the
    !! layer must write n_out entries and not one more.
    type(error_type), allocatable, intent(out) :: error
    type(linear_t) :: lay
    real(wp) :: buf(8)
    real(wp), parameter :: POISON = -99.0_wp
    integer :: i

    call make_layer(lay, error)
    if (allocated(error)) return

    buf = POISON
    call lay%forward(X_R, buf(1:N_OUT))

    do i = N_OUT + 1, size(buf)
      call check(error, buf(i), POISON, "forward wrote past n_out, at "//itoa(i), thr=0.0_wp)
      if (allocated(error)) return
    end do

    ! An input longer than n_in is a slice of a buffer too: the extra
    ! entries must be ignored, not folded in.
    call lay%forward([X_R, 7.0_wp, -3.0_wp], buf(1:N_OUT))
    do i = 1, N_OUT
      call check(error, buf(i), dot_product(W_R(i, :), X_R) + B_R(i), &
                 "forward read past n_in, component "//itoa(i), rel=.true., thr=RTOL)
      if (allocated(error)) return
    end do
  end subroutine

  subroutine test_forward_affine(error)
    !! The defining property: subtract the bias and the map is linear.
    type(error_type), allocatable, intent(out) :: error
    type(linear_t) :: lay
    real(wp) :: x1(N_IN), x2(N_IN), y1(N_OUT), y2(N_OUT), yc(N_OUT)
    real(wp), parameter :: a = 2.5_wp, c = -0.75_wp
    integer :: i

    call make_layer(lay, error)
    if (allocated(error)) return

    x1 = [1.3_wp, -0.4_wp]
    x2 = [-2.1_wp, 0.9_wp]

    call lay%forward(x1, y1)
    call lay%forward(x2, y2)
    call lay%forward(a*x1 + c*x2, yc)

    do i = 1, N_OUT
      call check(error, yc(i) - B_R(i), a*(y1(i) - B_R(i)) + c*(y2(i) - B_R(i)), &
                 "superposition violated in component "//itoa(i), rel=.true., thr=1.0e-11_wp)
      if (allocated(error)) return
    end do
  end subroutine

  subroutine test_dual_value(error)
    !! The dual path carries the same value as the real one. Both come out
    !! of one generated body, so this is what keeps `affine`'s specifics in
    !! step.
    type(error_type), allocatable, intent(out) :: error
    type(linear_t) :: lay
    type(dual1_n8) :: xd(N_IN), yd(N_OUT)
    real(wp) :: y(N_OUT)
    integer :: i

    call make_layer(lay, error)
    if (allocated(error)) return

    call lay%forward(X_R, y)
    call seed(xd, X_R, [1.0_wp, -2.0_wp])
    call lay%forward(xd, yd)

    do i = 1, N_OUT
      call check(error, yd(i)%v, y(i), "dual value differs from the real one, component " &
                 //itoa(i), thr=0.0_wp)
      if (allocated(error)) return
    end do
  end subroutine

  subroutine test_dual_jacobian(error)
    !! Seeding direction e_j has to reproduce column j of W exactly -- the
    !! layer's Jacobian is its weight matrix.
    type(error_type), allocatable, intent(out) :: error
    type(linear_t) :: lay
    type(dual1_n8) :: xd(N_IN), yd(N_OUT)
    real(wp) :: d(N_IN)
    integer :: i, j

    call make_layer(lay, error)
    if (allocated(error)) return

    do j = 1, N_IN
      d = 0.0_wp
      d(j) = 1.0_wp
      call seed(xd, X_R, d)
      call lay%forward(xd, yd)

      do i = 1, N_OUT
        call check(error, yd(i)%d(1), W_R(i, j), &
                   "dy("//itoa(i)//")/dx("//itoa(j)//") must be w("//itoa(i)//","//itoa(j)//")", &
                   thr=0.0_wp)
        if (allocated(error)) return
      end do
    end do
  end subroutine

  subroutine test_dual_second(error)
    !! An affine map has no curvature, whatever direction it is probed in.
    type(error_type), allocatable, intent(out) :: error
    type(linear_t) :: lay
    type(dual2_n8) :: xd(N_IN), yd(N_OUT)
    integer :: i

    call make_layer(lay, error)
    if (allocated(error)) return

    call seed2(xd, X_R, [0.6_wp, 0.8_wp])
    call lay%forward(xd, yd)

    do i = 1, N_OUT
      call check(error, yd(i)%d(1)%d(1), 0.0_wp, &
                 "an affine layer must have zero second derivative, component "//itoa(i), &
                 thr=0.0_wp)
      if (allocated(error)) return
    end do
  end subroutine

  subroutine test_backward_matmul(error)
    !! gx = W^T gy, term by term, on the non-square layer: a transposed index
    !! would not even have the right length.
    type(error_type), allocatable, intent(out) :: error
    type(linear_t) :: lay
    real(wp), parameter :: GY(N_OUT) = [0.7_wp, -1.3_wp, 0.45_wp]
    real(wp) :: gx(N_IN), ref(N_IN)
    integer :: j

    call make_layer(lay, error)
    if (allocated(error)) return

    call lay%backward(GY, gx)
    ref = matmul(transpose(W_R), GY)

    do j = 1, N_IN
      call check(error, gx(j), ref(j), "component "//itoa(j), rel=.true., thr=RTOL)
      if (allocated(error)) return
    end do
  end subroutine

  subroutine test_backward_adjoint(error)
    !! The defining property of the backward pass: gy . (W x) = (W^T gy) . x
    !! for any x and gy. The bias is taken out of forward first, since it
    !! does not enter the gradient.
    type(error_type), allocatable, intent(out) :: error
    type(linear_t) :: lay
    real(wp), parameter :: X1(N_IN) = [1.3_wp, -0.4_wp]
    real(wp), parameter :: GY(N_OUT) = [-0.2_wp, 0.9_wp, 1.6_wp]
    real(wp) :: y(N_OUT), gx(N_IN)

    call make_layer(lay, error)
    if (allocated(error)) return

    call lay%forward(X1, y)
    call lay%backward(GY, gx)

    call check(error, dot_product(GY, y - B_R), dot_product(gx, X1), &
               "backward is not the adjoint of forward", rel=.true., thr=RTOL)
  end subroutine

  subroutine test_backward_buffer(error)
    !! nn_mlp calls backward on slices of an oversized buffer too, so it must
    !! write n_in entries and read only n_out.
    type(error_type), allocatable, intent(out) :: error
    type(linear_t) :: lay
    real(wp) :: buf(8), gx(N_IN)
    real(wp), parameter :: POISON = -99.0_wp
    real(wp), parameter :: GY(N_OUT) = [0.7_wp, -1.3_wp, 0.45_wp]
    integer :: j

    call make_layer(lay, error)
    if (allocated(error)) return

    buf = POISON
    call lay%backward(GY, buf(1:N_IN))
    do j = N_IN + 1, size(buf)
      call check(error, buf(j), POISON, "backward wrote past n_in, at "//itoa(j), thr=0.0_wp)
      if (allocated(error)) return
    end do

    call lay%backward([GY, 7.0_wp, -3.0_wp], gx)
    do j = 1, N_IN
      call check(error, gx(j), dot_product(W_R(:, j), GY), &
                 "backward read past n_out, component "//itoa(j), rel=.true., thr=RTOL)
      if (allocated(error)) return
    end do
  end subroutine

  subroutine test_backward_dual(error)
    !! backward on a dual signal: the value lane is the real backward pass,
    !! exactly, and since backward is linear, the tangent along a seeded
    !! direction is W^T applied to that direction.
    type(error_type), allocatable, intent(out) :: error
    type(linear_t) :: lay
    type(dual1_n8) :: gyd(N_OUT), gxd(N_IN)
    real(wp), parameter :: GY(N_OUT) = [0.7_wp, -1.3_wp, 0.45_wp]
    real(wp), parameter :: D(N_OUT) = [-0.2_wp, 0.9_wp, 1.6_wp]
    real(wp) :: gx(N_IN), ref(N_IN)
    integer :: j

    call make_layer(lay, error)
    if (allocated(error)) return

    call seed(gyd, GY, D)
    call lay%backward(gyd, gxd)
    call lay%backward(GY, gx)
    ref = matmul(transpose(W_R), D)

    do j = 1, N_IN
      call check(error, gxd(j)%v, gx(j), "dual value differs from the real one, component " &
                 //itoa(j), thr=0.0_wp)
      if (allocated(error)) return
      call check(error, gxd(j)%d(1), ref(j), "tangent must be W^T d, component "//itoa(j), &
                 rel=.true., thr=RTOL)
      if (allocated(error)) return
    end do
  end subroutine

  ! --- helpers ----------------------------------------------------------

  subroutine make_layer(lay, error)
    !! The reference layer, with the init failure turned into a test failure
    !! so the caller can bail out before touching it.
    type(linear_t), intent(out) :: lay
    type(error_type), allocatable, intent(out) :: error
    character(len=:), allocatable :: msg
    logical :: ok

    call lay%init(W_R, B_R, ok, msg)
    if (.not. ok) call test_failed(error, "init failed on a valid layer: "//msg)
  end subroutine

  subroutine seed(xd, x, d)
    !! Load a first-order dual input with value `x` and seed direction `d`,
    !! so that the result's %d(1) is the directional derivative along d.
    type(dual1_n8), intent(out) :: xd(:)
    real(wp), intent(in) :: x(:), d(:)
    integer :: i

    xd = 0.0_wp
    do i = 1, size(xd)
      xd(i)%v = x(i)
      xd(i)%d(1) = d(i)
    end do
  end subroutine

  subroutine seed2(xd, x, d)
    !! The same at second order. Seeding `d` in both the inner and the
    !! outer dual is what makes %d(1)%d(1) the second derivative along d.
    type(dual2_n8), intent(out) :: xd(:)
    real(wp), intent(in) :: x(:), d(:)
    integer :: i

    xd = 0.0_wp
    do i = 1, size(xd)
      xd(i)%v%v = x(i)
      xd(i)%v%d(1) = d(i)
      xd(i)%d(1)%v = d(i)
    end do
  end subroutine

  pure function itoa(i) result(s)
    integer, intent(in) :: i
    character(len=2) :: s
    write (s, '(i0)') i
  end function
end module
