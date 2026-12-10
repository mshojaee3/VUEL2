module test_nn_mlp
  !! Unit tests for the feed-forward net in src/nn/mlp.f90.
  !!
  !! The forward pass is checked against a NumPy reference for a 2 -> 3 -> 1
  !! net with a squareplus hidden layer and a linear, bias-free output layer
  !! -- the shape the exported PANN has, in miniature. The derivatives are
  !! referenced against closed-form expressions differentiated by hand rather
  !! than against finite differences, so they pin the AD path to full
  !! precision instead of to 1e-6.
  use testdrive, only: new_unittest, unittest_type, error_type, check, test_failed
  use kinds, only: wp
  use forward_ad, only: dual1_n8, dual2_n8, ad_seed, ad_value, ad_grad, ad_hess, &
                        ad_jacobian, &
                        assignment(=)
  use nn_linear, only: linear_t
  use nn_activation, only: ACT_LINEAR, ACT_SOFTPLUS, ACT_SQUAREPLUS
  use nn_mlp, only: mlp_t
  implicit none
  private
  public :: collect_nn_mlp

  real(wp), parameter :: RTOL = 1.0e-13_wp

  integer, parameter :: N_IN = 2, N_HID = 3, N_OUT = 1

  real(wp), parameter :: W1(N_HID, N_IN) = reshape( &
    [0.3_wp, 1.1_wp, -0.4_wp, &
     -0.7_wp, 0.25_wp, 0.9_wp], [N_HID, N_IN])
  real(wp), parameter :: B1(N_HID) = [0.05_wp, -0.2_wp, 0.35_wp]
  real(wp), parameter :: W2(N_OUT, N_HID) = reshape([0.6_wp, -1.3_wp, 0.8_wp], [N_OUT, N_HID])
  real(wp), parameter :: X_R(N_IN) = [0.4_wp, -1.1_wp]

  ! NumPy, printed to 17 digits:
  !     z = W1 @ x + b1 ; y = W2 @ squareplus(z)
  real(wp), parameter :: Y_REF = 2.09143384359732565e-01_wp

  ! A net with two outputs, 2 -> 3 -> 2: the hidden layer of the reference
  ! net, and W1 transposed as a bias-free output layer.
  integer, parameter :: N_OUT2 = 2
  real(wp), parameter :: W2V(N_OUT2, N_HID) = transpose(W1)

  real(wp), parameter :: B_SQ = 4.0_wp
    !! The squareplus shift, an independent copy of SQUAREPLUS_B for the
    !! closed-form references below.

  ! Directions the derivatives below are taken along.
  real(wp), parameter :: DIRS(N_IN, 3) = reshape( &
    [1.0_wp, 0.0_wp, &
     0.0_wp, 1.0_wp, &
     0.6_wp, 0.8_wp], [N_IN, 3])

  ! d/dt  y(x + t d)  and  d2/dt2 y(x + t d)  at t = 0, from
  !     y'  = W2 @ (s'(z)  * (W1 d))
  !     y'' = W2 @ (s''(z) * (W1 d)**2)
  real(wp), parameter :: D1_REF(3) = [-6.74784404735924492e-01_wp, &
                                      -2.32683168199412871e-01_wp, &
                                      -5.91017177401084948e-01_wp]
  real(wp), parameter :: D2_REF(3) = [-3.57449045660663156e-01_wp, &
                                       1.63847175799099437e-01_wp, &
                                      -1.87320650948362644e-01_wp]

contains

  subroutine collect_nn_mlp(testsuite)
    type(unittest_type), allocatable, intent(out) :: testsuite(:)

    testsuite = [ &
      new_unittest("init-topology", test_init_topology), &
      new_unittest("init-rejects-wrong-activation-count", test_init_act_count), &
      new_unittest("init-rejects-a-broken-chain", test_init_broken_chain), &
      new_unittest("init-rejects-an-unknown-activation", test_init_bad_act), &
      new_unittest("init-rejects-an-unbuilt-layer", test_init_unbuilt_layer), &
      new_unittest("init-rejects-an-empty-net", test_init_empty), &
      new_unittest("forward-matches-the-reference", test_forward_value), &
      new_unittest("forward-derivatives-match-the-reference", test_forward_derivatives), &
      new_unittest("one-pass-gradient-matches-the-reference", test_vector_gradient), &
      new_unittest("one-pass-hessian-matches-the-reference", test_vector_hessian), &
      new_unittest("dual-value-matches-real", test_dual_value), &
      new_unittest("a-linear-net-is-the-matrix-product", test_linear_net), &
      new_unittest("a-one-layer-net-is-the-layer", test_single_layer), &
      new_unittest("forward-has-no-hidden-state", test_no_hidden_state), &
      new_unittest("forward-writes-only-n-out", test_output_buffer), &
      new_unittest("vector-output-jacobian", test_vector_jacobian), &
      new_unittest("vector-output-second-derivatives", test_vector_second), &
      new_unittest("vector-output-arbitrary-tangents", test_vector_tangents) &
      ]
  end subroutine

  ! --- tests ------------------------------------------------------------

  subroutine test_init_topology(error)
    !! n_max sizes the work arrays of a sweep, so a value too small would
    !! overrun them in the hot path.
    type(error_type), allocatable, intent(out) :: error
    type(mlp_t) :: net

    call make_net(net, error)
    if (allocated(error)) return

    call check(error, net%n_in(), N_IN, "n_in")
    if (allocated(error)) return
    call check(error, net%n_out(), N_OUT, "n_out")
    if (allocated(error)) return
    call check(error, net%n_max, max(N_IN, N_HID, N_OUT), &
               "n_max must cover the input and every layer output")
    if (allocated(error)) return
    call check(error, size(net%layers), 2, "layer count")
  end subroutine

  subroutine test_init_act_count(error)
    !! One activation per layer. A short list would leave a layer reading an
    !! activation code from beyond the end of the array.
    type(error_type), allocatable, intent(out) :: error
    type(mlp_t) :: net
    type(linear_t) :: layers(2)
    character(len=:), allocatable :: msg
    logical :: ok

    call make_layers(layers, error)
    if (allocated(error)) return

    call net%init(layers, [ACT_SQUAREPLUS], ok, msg)
    call check(error, ok, .false., "a short activation list was accepted")
    if (allocated(error)) return
    call check(error, len(msg) > 0, .true., "a rejected init must say why")
    if (allocated(error)) return
    call check(error, allocated(net%layers), .false., "a rejected net must be left unbuilt")
  end subroutine

  subroutine test_init_broken_chain(error)
    !! Layer widths that do not meet. This is what a model file listing its
    !! weights in the wrong order looks like from in here.
    type(error_type), allocatable, intent(out) :: error
    type(mlp_t) :: net
    type(linear_t) :: layers(2), swapped(2)
    character(len=:), allocatable :: msg
    logical :: ok

    call make_layers(layers, error)
    if (allocated(error)) return

    swapped(1) = layers(2)
    swapped(2) = layers(1)
    call net%init(swapped, [ACT_SQUAREPLUS, ACT_LINEAR], ok, msg)

    call check(error, ok, .false., "layers that do not chain were accepted")
    if (allocated(error)) return
    call check(error, index(msg, 'expects') > 0, .true., &
               "the message should name the mismatch, got: "//msg)
  end subroutine

  subroutine test_init_bad_act(error)
    !! An activation code this build cannot evaluate has to be caught here.
    !! Once the net is built, apply_act's only remaining option is to stop
    !! the analysis mid-increment.
    type(error_type), allocatable, intent(out) :: error
    type(mlp_t) :: net
    type(linear_t) :: layers(2)
    character(len=:), allocatable :: msg
    logical :: ok

    call make_layers(layers, error)
    if (allocated(error)) return

    call net%init(layers, [ACT_SQUAREPLUS, 99], ok, msg)
    call check(error, ok, .false., "an unknown activation code was accepted")
    if (allocated(error)) return
    call check(error, index(msg, '99') > 0, .true., &
               "the message should name the offending code, got: "//msg)
  end subroutine

  subroutine test_init_unbuilt_layer(error)
    !! A default-initialised layer, which is what a loader leaves behind
    !! when it gives up halfway through a model file.
    type(error_type), allocatable, intent(out) :: error
    type(mlp_t) :: net
    type(linear_t) :: layers(2)
    character(len=:), allocatable :: msg
    logical :: ok

    call layers(1)%init(W1, B1, ok, msg)
    if (.not. ok) then
      call test_failed(error, "reference layer 1 failed to build: "//msg)
      return
    end if
    ! layers(2) is left as it was declared.

    call net%init(layers, [ACT_SQUAREPLUS, ACT_LINEAR], ok, msg)
    call check(error, ok, .false., "an unbuilt layer was accepted")
    if (allocated(error)) return
    call check(error, index(msg, 'never built') > 0, .true., &
               "the message should say which layer, got: "//msg)
  end subroutine

  subroutine test_init_empty(error)
    type(error_type), allocatable, intent(out) :: error
    type(mlp_t) :: net
    type(linear_t), allocatable :: none(:)
    character(len=:), allocatable :: msg
    logical :: ok

    allocate (none(0))
    call net%init(none, [integer ::], ok, msg)

    call check(error, ok, .false., "a net with no layers was accepted")
    if (allocated(error)) return
    call check(error, net%n_in(), 0, "an unbuilt net has no width")
  end subroutine

  subroutine test_forward_value(error)
    !! Against NumPy, on the real path.
    type(error_type), allocatable, intent(out) :: error
    type(mlp_t) :: net
    real(wp) :: y(N_OUT)

    call make_net(net, error)
    if (allocated(error)) return

    call net%forward(X_R, y)
    call check(error, y(1), Y_REF, "forward disagrees with the NumPy reference", &
               rel=.true., thr=RTOL)
  end subroutine

  subroutine test_forward_derivatives(error)
    !! Against NumPy, on the dual path, in three directions. The two
    !! coordinate directions pin the gradient; the oblique one would catch a
    !! second-derivative term that only happens to vanish on the axes.
    type(error_type), allocatable, intent(out) :: error
    type(mlp_t) :: net
    type(dual2_n8) :: xd(N_IN), yd(N_OUT)
    integer :: k

    call make_net(net, error)
    if (allocated(error)) return

    do k = 1, size(DIRS, 2)
      call seed2(xd, X_R, DIRS(:, k))
      call net%forward(xd, yd)

      call check(error, yd(1)%v%v, Y_REF, "value along direction "//itoa(k), &
                 rel=.true., thr=RTOL)
      if (allocated(error)) return
      call check(error, yd(1)%v%d(1), D1_REF(k), "first derivative along direction "//itoa(k), &
                 rel=.true., thr=RTOL)
      if (allocated(error)) return
      call check(error, yd(1)%d(1)%d(1), D2_REF(k), "second derivative along direction "//itoa(k), &
                 rel=.true., thr=RTOL)
      if (allocated(error)) return
    end do
  end subroutine

  subroutine test_vector_gradient(error)
    !! The same net on dual1_n8, which carries all eight seed directions at
    !! once: one pass returns the whole gradient, where a dual carrying a
    !! single direction needs one pass per direction. Referenced against the same NumPy derivatives,
    !! so the two modes are pinned to one set of numbers.
    type(error_type), allocatable, intent(out) :: error
    type(mlp_t) :: net
    type(dual1_n8) :: xd(N_IN), yd(N_OUT)
    real(wp) :: g(8)
    logical :: ok

    call make_net(net, error)
    if (allocated(error)) return

    call ad_seed(xd, X_R, ok)
    call check(error, ok, "ad_seed rejected an input it should accept")
    if (allocated(error)) return

    call net%forward(xd, yd)
    g = ad_grad(yd(1))

    call check(error, ad_value(yd(1)), Y_REF, "value on the vector-mode path", &
               rel=.true., thr=RTOL)
    if (allocated(error)) return

    ! Directions 1 and 2 are the coordinate directions of DIRS.
    call check(error, g(1), D1_REF(1), "d/dx1 from one pass", rel=.true., thr=RTOL)
    if (allocated(error)) return
    call check(error, g(2), D1_REF(2), "d/dx2 from one pass", rel=.true., thr=RTOL)
    if (allocated(error)) return

    ! The oblique direction is a combination of the two, and has to come
    ! out of the same gradient.
    call check(error, DIRS(1, 3)*g(1) + DIRS(2, 3)*g(2), D1_REF(3), &
               "oblique directional derivative from one pass", rel=.true., thr=RTOL)
    if (allocated(error)) return

    ! The net has two inputs and the type has eight directions; the six
    ! that were never seeded must carry nothing.
    call check(error, maxval(abs(g(N_IN + 1:))), 0.0_wp, &
               "an unseeded direction picked up a derivative", thr=0.0_wp)
  end subroutine

  subroutine test_vector_hessian(error)
    !! dual2_n8 on the same net: value, gradient and the full Hessian out
    !! of a single pass. The second directional derivative along d is
    !! d . H d, which is what ties H to the NumPy reference.
    type(error_type), allocatable, intent(out) :: error
    type(mlp_t) :: net
    type(dual2_n8) :: xd(N_IN), yd(N_OUT)
    real(wp) :: g(8), h(8, 8), d(N_IN)
    logical :: ok

    call make_net(net, error)
    if (allocated(error)) return

    call ad_seed(xd, X_R, ok)
    call check(error, ok, "ad_seed rejected an input it should accept")
    if (allocated(error)) return

    call net%forward(xd, yd)
    g = ad_grad(yd(1))
    h = ad_hess(yd(1))

    call check(error, ad_value(yd(1)), Y_REF, "value at second order", &
               rel=.true., thr=RTOL)
    if (allocated(error)) return
    call check(error, g(1), D1_REF(1), "d/dx1 at second order", rel=.true., thr=RTOL)
    if (allocated(error)) return

    ! On a coordinate direction the second directional derivative is the
    ! diagonal entry.
    call check(error, h(1, 1), D2_REF(1), "d2/dx1**2 from one pass", rel=.true., thr=RTOL)
    if (allocated(error)) return
    call check(error, h(2, 2), D2_REF(2), "d2/dx2**2 from one pass", rel=.true., thr=RTOL)
    if (allocated(error)) return

    d = DIRS(:, 3)
    call check(error, dot_product(d, matmul(h(1:N_IN, 1:N_IN), d)), D2_REF(3), &
               "oblique second derivative from one pass", rel=.true., thr=RTOL)
    if (allocated(error)) return

    ! Not bit for bit: the two mixed partials sit at y%d(1)%d(2) and
    ! y%d(2)%d(1), which are separate accumulations through the net.
    call check(error, abs(h(1, 2) - h(2, 1)), 0.0_wp, &
               "the Hessian came out asymmetric", thr=RTOL*maxval(abs(h)))
    if (allocated(error)) return

    call check(error, maxval(abs(h(N_IN + 1:, :))), 0.0_wp, &
               "an unseeded direction picked up a second derivative", thr=0.0_wp)
  end subroutine

  subroutine test_dual_value(error)
    !! On a first-order dual signal the value comes from the real sweep
    !! inside the derivative rule, so it must equal the real `forward` bit
    !! for bit.
    type(error_type), allocatable, intent(out) :: error
    type(mlp_t) :: net
    type(dual1_n8) :: xd(N_IN), yd(N_OUT)
    real(wp) :: y(N_OUT)

    call make_net(net, error)
    if (allocated(error)) return

    call net%forward(X_R, y)
    call seed(xd, X_R, [1.0_wp, -2.0_wp])
    call net%forward(xd, yd)

    call check(error, yd(1)%v, y(1), "the dual path returns a different value", thr=0.0_wp)
  end subroutine

  subroutine test_linear_net(error)
    !! With every activation linear the net collapses to W2*(W1 x + b1),
    !! which is an independent expression of the whole layer loop -- the
    !! buffer hand-off included.
    type(error_type), allocatable, intent(out) :: error
    type(mlp_t) :: net
    type(linear_t) :: layers(2)
    real(wp) :: y(N_OUT), ref(N_OUT)
    character(len=:), allocatable :: msg
    logical :: ok

    call make_layers(layers, error)
    if (allocated(error)) return

    call net%init(layers, [ACT_LINEAR, ACT_LINEAR], ok, msg)
    if (.not. ok) then
      call test_failed(error, "a linear net failed to build: "//msg)
      return
    end if

    call net%forward(X_R, y)
    ref = matmul(W2, matmul(W1, X_R) + B1)

    call check(error, y(1), ref(1), "a linear net is not the matrix product", &
               rel=.true., thr=RTOL)
  end subroutine

  subroutine test_single_layer(error)
    !! The loop has to handle one layer: no intermediate copy happens at
    !! all, and the only activation is the output one.
    type(error_type), allocatable, intent(out) :: error
    type(mlp_t) :: net
    type(linear_t) :: lay(1)
    real(wp) :: y(N_HID), yl(N_HID)
    character(len=:), allocatable :: msg
    logical :: ok
    integer :: i

    call lay(1)%init(W1, B1, ok, msg)
    if (.not. ok) then
      call test_failed(error, "layer failed to build: "//msg)
      return
    end if

    call net%init(lay, [ACT_SOFTPLUS], ok, msg)
    if (.not. ok) then
      call test_failed(error, "one-layer net failed to build: "//msg)
      return
    end if

    call check(error, net%n_max, max(N_IN, N_HID), "n_max of a one-layer net")
    if (allocated(error)) return

    call net%forward(X_R, y)

    ! The same thing done by hand: the bare layer, then the activation.
    call lay(1)%forward(X_R, yl)
    do i = 1, N_HID
      call check(error, y(i), log(1.0_wp + exp(yl(i))), &
                 "one-layer net, component "//itoa(i), rel=.true., thr=RTOL)
      if (allocated(error)) return
    end do
  end subroutine

  subroutine test_no_hidden_state(error)
    !! forward is called from several threads at once, so the net must carry
    !! nothing over between calls: the same input has to give the same
    !! answer whatever ran in between.
    type(error_type), allocatable, intent(out) :: error
    type(mlp_t) :: net
    real(wp) :: y1(N_OUT), y2(N_OUT), yother(N_OUT)

    call make_net(net, error)
    if (allocated(error)) return

    call net%forward(X_R, y1)
    call net%forward([3.7_wp, 2.2_wp], yother)
    call net%forward(X_R, y2)

    call check(error, y2(1), y1(1), "forward is not repeatable", thr=0.0_wp)
    if (allocated(error)) return
    call check(error, abs(yother(1) - y1(1)) > 0.0_wp, .true., &
               "the intervening call should have produced a different answer")
  end subroutine

  subroutine test_output_buffer(error)
    !! The caller passes whatever it has; forward defines n_out entries.
    type(error_type), allocatable, intent(out) :: error
    type(mlp_t) :: net
    real(wp) :: y(4)
    real(wp), parameter :: POISON = -99.0_wp
    integer :: i

    call make_net(net, error)
    if (allocated(error)) return

    y = POISON
    call net%forward(X_R, y)

    call check(error, y(1), Y_REF, "output", rel=.true., thr=RTOL)
    if (allocated(error)) return
    do i = N_OUT + 1, size(y)
      call check(error, y(i), POISON, "forward wrote past n_out, at "//itoa(i), thr=0.0_wp)
      if (allocated(error)) return
    end do
  end subroutine

  subroutine test_vector_jacobian(error)
    !! A net with several outputs on dual1_n8: the Jacobian against the
    !! closed form J = W2 diag(s'(z)) W1, z = W1 x + b1.
    type(error_type), allocatable, intent(out) :: error
    type(mlp_t) :: net
    type(dual1_n8) :: xd(N_IN), yd(N_OUT2)
    real(wp) :: jac(N_OUT2, 8), ref(N_OUT2, N_IN)
    logical :: ok
    integer :: i, j

    call make_vector_net(net, error)
    if (allocated(error)) return

    call ad_seed(xd, X_R, ok)
    call net%forward(xd, yd)
    jac = ad_jacobian(yd)
    ref = closed_jacobian(X_R)

    do j = 1, N_OUT2
      do i = 1, N_IN
        call check(error, jac(j, i), ref(j, i), "d y"//itoa(j)//" / d x"//itoa(i), &
                   rel=.true., thr=RTOL)
        if (allocated(error)) return
      end do
    end do
  end subroutine

  subroutine test_vector_second(error)
    !! A net with several outputs on dual2_n8: along a direction d, the first
    !! derivative is (J d)_j and the second
    !!     y''_j = sum_h W2(j,h) s''(z_h) (W1 d)_h**2.
    type(error_type), allocatable, intent(out) :: error
    type(mlp_t) :: net
    type(dual2_n8) :: xd(N_IN), yd(N_OUT2)
    real(wp) :: z(N_HID), r(N_HID), w1d(N_HID), d(N_IN), d1(N_OUT2), d2(N_OUT2)
    integer :: j

    call make_vector_net(net, error)
    if (allocated(error)) return

    d = DIRS(:, 3)
    call seed2(xd, X_R, d)
    call net%forward(xd, yd)

    z = matmul(W1, X_R) + B1
    r = sqrt(z*z + B_SQ)
    w1d = matmul(W1, d)
    d1 = matmul(closed_jacobian(X_R), d)
    d2 = matmul(W2V, 0.5_wp*B_SQ/r**3*w1d**2)

    do j = 1, N_OUT2
      call check(error, yd(j)%v%d(1), d1(j), "first derivative of output "//itoa(j), &
                 rel=.true., thr=RTOL)
      if (allocated(error)) return
      call check(error, yd(j)%d(1)%d(1), d2(j), "second derivative of output "//itoa(j), &
                 rel=.true., thr=RTOL)
      if (allocated(error)) return
    end do
  end subroutine

  subroutine test_vector_tangents(error)
    !! Arbitrary, non-identity tangents in all eight directions: the
    !! output's tangents are the Jacobian times the input's,
    !! y(j)%d(k) = sum_i J(j,i) x(i)%d(k).
    type(error_type), allocatable, intent(out) :: error
    type(mlp_t) :: net
    type(dual1_n8) :: xd(N_IN), yd(N_OUT2)
    real(wp) :: tan(N_IN, 8), ref(N_OUT2, 8)
    integer :: i, j, k

    call make_vector_net(net, error)
    if (allocated(error)) return

    xd = 0.0_wp
    do i = 1, N_IN
      xd(i)%v = X_R(i)
      do k = 1, 8
        tan(i, k) = sin(real(3*k + 5*i, wp))
        xd(i)%d(k) = tan(i, k)
      end do
    end do

    call net%forward(xd, yd)
    ref = matmul(closed_jacobian(X_R), tan)

    do j = 1, N_OUT2
      do k = 1, 8
        call check(error, yd(j)%d(k), ref(j, k), "output "//itoa(j)//", direction "//itoa(k), &
                   rel=.true., thr=RTOL)
        if (allocated(error)) return
      end do
    end do
  end subroutine

  ! --- helpers ----------------------------------------------------------

  subroutine make_vector_net(net, error)
    !! The 2 -> 3 -> 2 net: squareplus hidden layer, linear output layer.
    type(mlp_t), intent(out) :: net
    type(error_type), allocatable, intent(out) :: error
    type(linear_t) :: layers(2)
    character(len=:), allocatable :: msg
    logical :: ok

    call layers(1)%init(W1, B1, ok, msg)
    if (ok) call layers(2)%init(W2V, ok=ok, msg=msg)
    if (ok) call net%init(layers, [ACT_SQUAREPLUS, ACT_LINEAR], ok, msg)
    if (.not. ok) call test_failed(error, "the two-output net failed to build: "//msg)
  end subroutine

  pure function closed_jacobian(x) result(jac)
    !! J = W2 diag(s'(z)) W1 for the 2 -> 3 -> 2 net, s' = 0.5*(1 + z/r).
    real(wp), intent(in) :: x(N_IN)
    real(wp) :: jac(N_OUT2, N_IN)
    real(wp) :: z(N_HID), ds(N_HID)
    integer :: h

    z = matmul(W1, x) + B1
    ds = 0.5_wp*(1.0_wp + z/sqrt(z*z + B_SQ))
    jac = 0.0_wp
    do h = 1, N_HID
      jac = jac + ds(h)*spread(W2V(:, h), 2, N_IN)*spread(W1(h, :), 1, N_OUT2)
    end do
  end function

  subroutine make_layers(layers, error)
    !! The two reference layers: 2 -> 3 with a bias, 3 -> 1 without one.
    type(linear_t), intent(out) :: layers(2)
    type(error_type), allocatable, intent(out) :: error
    character(len=:), allocatable :: msg
    logical :: ok

    call layers(1)%init(W1, B1, ok, msg)
    if (.not. ok) then
      call test_failed(error, "reference layer 1 failed to build: "//msg)
      return
    end if

    call layers(2)%init(W2, ok=ok, msg=msg)
    if (.not. ok) call test_failed(error, "reference layer 2 failed to build: "//msg)
  end subroutine

  subroutine make_net(net, error)
    !! The reference net the NumPy values above were computed for.
    type(mlp_t), intent(out) :: net
    type(error_type), allocatable, intent(out) :: error
    type(linear_t) :: layers(2)
    character(len=:), allocatable :: msg
    logical :: ok

    call make_layers(layers, error)
    if (allocated(error)) return

    call net%init(layers, [ACT_SQUAREPLUS, ACT_LINEAR], ok, msg)
    if (.not. ok) call test_failed(error, "the reference net failed to build: "//msg)
  end subroutine

  subroutine seed(xd, x, d)
    !! Value `x`, seed direction `d`, first order.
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
