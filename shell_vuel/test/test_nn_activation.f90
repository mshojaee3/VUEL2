module test_nn_activation
  !! Unit tests for the activation functions in src/nn/activation.f90.
  !!
  !! Every expected value is written out here from the closed form, never
  !! taken from the implementation. That matters twice over for this module:
  !! the real path rearranges each activation against overflow and
  !! cancellation while the dual path reaches the same function through the
  !! AD package's analytic derivatives, so only an independent reference can
  !! tell whether the two agree with the maths.
  !!
  !! The dual tests run on dual2_n8 seeded along one direction, which is
  !! what makes a first and a second derivative readable from one pass.
  use testdrive, only: new_unittest, unittest_type, error_type, check
  use kinds, only: wp
  use forward_ad, only: dual1_n8, dual2_n8, assignment(=)
  use nn_activation, only: ACT_LINEAR, ACT_SOFTPLUS, ACT_SQUAREPLUS, &
                           apply_act, softplus, squareplus, &
                           apply_act_with_deriv, softplus_vd, squareplus_vd, &
                           act_from_name, act_name
  implicit none
  private
  public :: collect_nn_activation

  real(wp), parameter :: RTOL = 1.0e-13_wp

  real(wp), parameter :: B = 4.0_wp
    !! The shift squareplus is built on. Must track SQUAREPLUS_B in
    !! src/nn/activation.f90; the value is not exported, so this is the
    !! independent copy the references below are derived from.

  ! A spread of arguments: both signs, the origin, and the two extremes
  ! where a naive implementation of either function comes apart.
  real(wp), parameter :: XS(7) = [-1.0e8_wp, -3.0_wp, -0.5_wp, 0.0_wp, &
                                  0.75_wp, 2.5_wp, 30.0_wp]

contains

  subroutine collect_nn_activation(testsuite)
    type(unittest_type), allocatable, intent(out) :: testsuite(:)

    testsuite = [ &
      new_unittest("codes-are-distinct", test_codes_distinct), &
      new_unittest("softplus-real", test_softplus_real), &
      new_unittest("softplus-no-overflow", test_softplus_no_overflow), &
      new_unittest("squareplus-real", test_squareplus_real), &
      new_unittest("squareplus-no-cancellation", test_squareplus_no_cancellation), &
      new_unittest("both-are-positive-and-increasing", test_monotone), &
      new_unittest("linear-is-the-identity", test_linear_identity), &
      new_unittest("apply-act-maps-the-whole-vector", test_apply_act_vector), &
      new_unittest("dual-value-matches-real", test_dual_value), &
      new_unittest("softplus-dual-derivatives", test_softplus_derivatives), &
      new_unittest("squareplus-dual-derivatives", test_squareplus_derivatives), &
      new_unittest("squareplus-dual-no-cancellation", test_squareplus_dual_no_cancellation), &
      new_unittest("with-deriv-values-match-apply-act", test_with_deriv_values), &
      new_unittest("with-deriv-softplus", test_with_deriv_softplus), &
      new_unittest("with-deriv-squareplus", test_with_deriv_squareplus), &
      new_unittest("with-deriv-linear", test_with_deriv_linear), &
      new_unittest("with-deriv-matches-dual", test_with_deriv_dual), &
      new_unittest("vd-on-duals-carries-the-second-derivative", test_vd_dual_second), &
      new_unittest("with-deriv-on-duals", test_with_deriv_on_duals), &
      new_unittest("act-from-name", test_act_from_name), &
      new_unittest("act-from-name-rejects-unknown", test_act_from_name_unknown), &
      new_unittest("act-name-round-trip", test_act_name_round_trip) &
      ]
  end subroutine

  ! --- tests ------------------------------------------------------------

  subroutine test_codes_distinct(error)
    !! The codes are stored in model files and compared with select case, so
    !! two of them colliding would silently alias one activation onto another.
    type(error_type), allocatable, intent(out) :: error

    call check(error, ACT_LINEAR /= ACT_SOFTPLUS, .true., "LINEAR collides with SOFTPLUS")
    if (allocated(error)) return
    call check(error, ACT_LINEAR /= ACT_SQUAREPLUS, .true., "LINEAR collides with SQUAREPLUS")
    if (allocated(error)) return
    call check(error, ACT_SOFTPLUS /= ACT_SQUAREPLUS, .true., "SOFTPLUS collides with SQUAREPLUS")
  end subroutine

  subroutine test_softplus_real(error)
    !! log(1 + exp(x)), evaluated where that form is safe to write directly.
    type(error_type), allocatable, intent(out) :: error
    integer :: i

    do i = 2, 6 ! skip -1e8 and 30, covered by the reference below
      call check(error, softplus(XS(i)), log(1.0_wp + exp(XS(i))), &
                 "softplus at x = "//rtoa(XS(i)), rel=.true., thr=RTOL)
      if (allocated(error)) return
    end do

    call check(error, softplus(0.0_wp), log(2.0_wp), "softplus(0) must be log 2", &
               rel=.true., thr=RTOL)
  end subroutine

  subroutine test_softplus_no_overflow(error)
    !! The point of writing softplus as max(x,0) + log(1 + exp(-|x|)): the
    !! naive log(1 + exp(x)) is +Inf beyond x ~ 709, where the answer is x.
    type(error_type), allocatable, intent(out) :: error
    real(wp) :: y

    y = softplus(800.0_wp)
    call check(error, y > 0.0_wp .and. y < huge(1.0_wp), .true., &
               "softplus(800) overflowed")
    if (allocated(error)) return
    call check(error, y, 800.0_wp, "softplus(800) must be x to working precision", &
               rel=.true., thr=RTOL)
    if (allocated(error)) return

    ! The other tail underflows rather than overflowing, and no
    ! implementation can help that: softplus(x) ~ exp(x) there, 1 + exp(-40)
    ! rounds to 1, and below x ~ -745 the true value is smaller than the
    ! smallest denormal. So the requirement is that the result stays a
    ! finite number in [0, exp(x)] -- never a negative, never a NaN, which
    ! is what a rearranged formula gets wrong.
    y = softplus(-40.0_wp)
    call check(error, y >= 0.0_wp .and. y <= exp(-40.0_wp), .true., &
               "softplus(-40) left the interval [0, exp(x)]")
    if (allocated(error)) return
    y = softplus(-1.0e8_wp)
    call check(error, y >= 0.0_wp .and. y < 1.0_wp, .true., &
               "softplus(-1e8) is not a finite non-negative number")
  end subroutine

  subroutine test_squareplus_real(error)
    !! 0.5*(x + sqrt(x**2 + b)).
    type(error_type), allocatable, intent(out) :: error
    integer :: i

    do i = 2, 7
      call check(error, squareplus(XS(i)), ref_squareplus(XS(i)), &
                 "squareplus at x = "//rtoa(XS(i)), rel=.true., thr=RTOL)
      if (allocated(error)) return
    end do

    ! squareplus(0) = sqrt(b)/2, which is 1 for b = 4.
    call check(error, squareplus(0.0_wp), 0.5_wp*sqrt(B), "squareplus(0)", &
               rel=.true., thr=RTOL)
  end subroutine

  subroutine test_squareplus_no_cancellation(error)
    !! Deep in the negative tail, x + sqrt(x**2 + b) cancels away every
    !! significant digit: at x = -1e8 the naive form returns 7.45e-9 against
    !! the true 1e-8. The identity 0.5*b/(sqrt(x**2 + b) - x) does not.
    type(error_type), allocatable, intent(out) :: error
    real(wp), parameter :: x = -1.0e8_wp

    ! b/(2*(sqrt(x**2+b) + |x|)) -> b/(4|x|) = 1e-8, to a relative 1e-16.
    call check(error, squareplus(x), 1.0e-8_wp, &
               "squareplus lost its significant digits to cancellation", &
               rel=.true., thr=1.0e-12_wp)
  end subroutine

  subroutine test_monotone(error)
    !! Both activations are positive and increasing -- the properties the
    !! PANN convexity arguments lean on.
    !!
    !! Positivity is asserted as `>= 0` for softplus and `> 0` for
    !! squareplus, which is the strongest either can hold to in floating
    !! point: softplus decays exponentially and is genuinely zero once the
    !! true value falls under the smallest denormal, whereas squareplus
    !! decays like b/(4|x|) and stays representable far past the sample
    !! range below. A negative from either would be the real defect.
    type(error_type), allocatable, intent(out) :: error
    integer :: i

    do i = 1, size(XS)
      call check(error, softplus(XS(i)) >= 0.0_wp, .true., &
                 "softplus went negative at x = "//rtoa(XS(i)))
      if (allocated(error)) return
      call check(error, squareplus(XS(i)) > 0.0_wp, .true., &
                 "squareplus not positive at x = "//rtoa(XS(i)))
      if (allocated(error)) return
    end do

    do i = 2, size(XS)
      call check(error, softplus(XS(i)) > softplus(XS(i - 1)), .true., &
                 "softplus not increasing at x = "//rtoa(XS(i)))
      if (allocated(error)) return
      call check(error, squareplus(XS(i)) > squareplus(XS(i - 1)), .true., &
                 "squareplus not increasing at x = "//rtoa(XS(i)))
      if (allocated(error)) return
    end do
  end subroutine

  subroutine test_linear_identity(error)
    !! ACT_LINEAR must leave the signal bit-for-bit alone, on both paths.
    type(error_type), allocatable, intent(out) :: error
    real(wp) :: y(size(XS))
    type(dual2_n8) :: d(2)
    integer :: i

    y = XS
    call apply_act(y, ACT_LINEAR)
    do i = 1, size(XS)
      call check(error, y(i), XS(i), "ACT_LINEAR changed component "//itoa(i), thr=0.0_wp)
      if (allocated(error)) return
    end do

    call seed_jet(d(1), 1.25_wp, 2.0_wp, -3.0_wp)
    call seed_jet(d(2), -0.5_wp, 1.0_wp, 0.0_wp)
    call apply_act(d, ACT_LINEAR)
    call check(error, d(1)%v%v, 1.25_wp, "ACT_LINEAR changed the dual value", thr=0.0_wp)
    if (allocated(error)) return
    call check(error, d(1)%v%d(1), 2.0_wp, "ACT_LINEAR changed the first derivative", thr=0.0_wp)
    if (allocated(error)) return
    call check(error, d(1)%d(1)%d(1), -3.0_wp, "ACT_LINEAR changed the second derivative", thr=0.0_wp)
  end subroutine

  subroutine test_apply_act_vector(error)
    !! apply_act maps every entry, not just the first: a length-one loop
    !! bound would pass every scalar test above.
    type(error_type), allocatable, intent(out) :: error
    real(wp) :: y(size(XS))
    integer :: i

    y = XS
    call apply_act(y, ACT_SOFTPLUS)
    do i = 1, size(XS)
      call check(error, y(i), softplus(XS(i)), "apply_act missed component "//itoa(i), &
                 thr=0.0_wp)
      if (allocated(error)) return
    end do

    y = XS
    call apply_act(y, ACT_SQUAREPLUS)
    do i = 1, size(XS)
      call check(error, y(i), squareplus(XS(i)), "apply_act missed component "//itoa(i), &
                 thr=0.0_wp)
      if (allocated(error)) return
    end do
  end subroutine

  subroutine test_dual_value(error)
    !! The value carried by the dual path must agree with the real path,
    !! even though the two are computed by different expressions.
    type(error_type), allocatable, intent(out) :: error
    type(dual2_n8) :: d(1)
    integer :: i

    do i = 2, 6
      call seed_jet(d(1), XS(i), 1.0_wp, 0.0_wp)
      call apply_act(d, ACT_SOFTPLUS)
      call check(error, d(1)%v%v, softplus(XS(i)), &
                 "dual softplus value at x = "//rtoa(XS(i)), rel=.true., thr=RTOL)
      if (allocated(error)) return

      call seed_jet(d(1), XS(i), 1.0_wp, 0.0_wp)
      call apply_act(d, ACT_SQUAREPLUS)
      call check(error, d(1)%v%v, squareplus(XS(i)), &
                 "dual squareplus value at x = "//rtoa(XS(i)), rel=.true., thr=RTOL)
      if (allocated(error)) return
    end do
  end subroutine

  subroutine test_softplus_derivatives(error)
    !! d/dx log(1+exp(x)) = sigmoid(x), d2/dx2 = sigmoid*(1-sigmoid).
    type(error_type), allocatable, intent(out) :: error
    type(dual2_n8) :: d(1)
    real(wp) :: s
    integer :: i

    do i = 2, 6
      call seed_jet(d(1), XS(i), 1.0_wp, 0.0_wp)
      call apply_act(d, ACT_SOFTPLUS)

      s = 1.0_wp/(1.0_wp + exp(-XS(i)))
      call check(error, d(1)%v%d(1), s, "softplus' at x = "//rtoa(XS(i)), &
                 rel=.true., thr=RTOL)
      if (allocated(error)) return
      call check(error, d(1)%d(1)%d(1), s*(1.0_wp - s), "softplus'' at x = "//rtoa(XS(i)), &
                 rel=.true., thr=RTOL)
      if (allocated(error)) return
    end do
  end subroutine

  subroutine test_squareplus_derivatives(error)
    !! s'  = 0.5*(1 + x/sqrt(x**2+b))
    !! s'' = 0.5*b/(x**2+b)**1.5
    !!
    !! The tightest check on the AD package's squareplus: a wrong
    !! derivative there would still give the right value and the wrong
    !! slope.
    type(error_type), allocatable, intent(out) :: error
    type(dual2_n8) :: d(1)
    real(wp) :: r, x
    integer :: i

    do i = 2, 6
      x = XS(i)
      call seed_jet(d(1), x, 1.0_wp, 0.0_wp)
      call apply_act(d, ACT_SQUAREPLUS)

      r = sqrt(x*x + B)
      call check(error, d(1)%v%d(1), 0.5_wp*(1.0_wp + x/r), &
                 "squareplus' at x = "//rtoa(x), rel=.true., thr=RTOL)
      if (allocated(error)) return
      call check(error, d(1)%d(1)%d(1), 0.5_wp*B/r**3, &
                 "squareplus'' at x = "//rtoa(x), rel=.true., thr=RTOL)
      if (allocated(error)) return
    end do

    ! A non-unit seed direction must scale the derivatives by v and v**2.
    x = 0.75_wp
    call seed_jet(d(1), x, 2.0_wp, 0.0_wp)
    call apply_act(d, ACT_SQUAREPLUS)
    r = sqrt(x*x + B)
    call check(error, d(1)%v%d(1), 2.0_wp*0.5_wp*(1.0_wp + x/r), &
               "squareplus' does not scale with the seed direction", rel=.true., thr=RTOL)
    if (allocated(error)) return
    call check(error, d(1)%d(1)%d(1), 4.0_wp*0.5_wp*B/r**3, &
               "squareplus'' does not scale with the seed direction squared", &
               rel=.true., thr=RTOL)
  end subroutine

  subroutine test_squareplus_dual_no_cancellation(error)
    !! The dual path takes the same cancellation-safe branch as the real one
    !! (test_squareplus_no_cancellation is its counterpart). Deep in the
    !! negative tail the naive 0.5*(x + sqrt(x**2+b)) loses the value --
    !! 7.45e-9 against a true 1e-8 -- and loses the slope with it, returning
    !! 7.5e-17 against a true 1e-16. The slope is what feeds the resultants,
    !! so it is the one that matters here.
    !!
    !! The second derivative is deliberately not checked at this x. The true
    !! s'' = 0.5*b/(x**2+b)**1.5 is 2e-24 and arises as the difference of two
    !! terms of size 1e-8; no arrangement of a square root's second
    !! derivative survives that, and nothing downstream reads a second
    !! derivative outside init_normalization, which evaluates at zero
    !! strain.
    type(error_type), allocatable, intent(out) :: error
    type(dual2_n8) :: d(1)
    real(wp), parameter :: x = -1.0e8_wp
    real(wp) :: r

    call seed_jet(d(1), x, 1.0_wp, 0.0_wp)
    call apply_act(d, ACT_SQUAREPLUS)

    ! b/(4|x|) = 1e-8.
    call check(error, d(1)%v%v, 1.0e-8_wp, &
               "dual squareplus lost its value to cancellation", &
               rel=.true., thr=1.0e-12_wp)
    if (allocated(error)) return

    ! s' = 0.5*(1 + x/r) rewritten as 0.5*b/(r*(r - x)), so that the
    ! reference does not cancel either: 0.5*4/(1e8*2e8) = 1e-16.
    r = sqrt(x*x + B)
    call check(error, d(1)%v%d(1), 0.5_wp*B/(r*(r - x)), &
               "dual squareplus lost its slope to cancellation", &
               rel=.true., thr=1.0e-12_wp)
  end subroutine

  subroutine test_with_deriv_values(error)
    !! apply_act_with_deriv returns the same values as apply_act, bit for
    !! bit: the backward pass of the net must not change the value it
    !! differentiates.
    type(error_type), allocatable, intent(out) :: error
    real(wp) :: y(size(XS)), yd(size(XS)), dy(size(XS))
    integer, parameter :: ACTS(3) = [ACT_LINEAR, ACT_SOFTPLUS, ACT_SQUAREPLUS]
    integer :: i, a

    do a = 1, size(ACTS)
      y = XS
      call apply_act(y, ACTS(a))
      yd = XS
      call apply_act_with_deriv(yd, ACTS(a), dy)
      do i = 1, size(XS)
        call check(error, yd(i), y(i), act_name(ACTS(a))//" value differs from apply_act at x = " &
                   //rtoa(XS(i)), thr=0.0_wp)
        if (allocated(error)) return
      end do
    end do
  end subroutine

  subroutine test_with_deriv_softplus(error)
    !! The derivative of softplus is the logistic function, and stays a
    !! finite number in [0, 1] in both tails.
    type(error_type), allocatable, intent(out) :: error
    real(wp) :: y(1), dy(1)
    integer :: i

    do i = 2, 6
      y = XS(i)
      call apply_act_with_deriv(y, ACT_SOFTPLUS, dy)
      call check(error, dy(1), 1.0_wp/(1.0_wp + exp(-XS(i))), &
                 "softplus' at x = "//rtoa(XS(i)), rel=.true., thr=RTOL)
      if (allocated(error)) return
    end do

    y = 800.0_wp
    call apply_act_with_deriv(y, ACT_SOFTPLUS, dy)
    call check(error, dy(1), 1.0_wp, "softplus'(800) must be 1", thr=0.0_wp)
    if (allocated(error)) return

    y = -800.0_wp
    call apply_act_with_deriv(y, ACT_SOFTPLUS, dy)
    call check(error, dy(1) >= 0.0_wp .and. dy(1) <= exp(-700.0_wp), .true., &
               "softplus'(-800) is not a finite number near zero")
  end subroutine

  subroutine test_with_deriv_squareplus(error)
    !! s' = 0.5*(1 + x/sqrt(x**2+b)), and in the negative tail the
    !! cancellation-free 0.5*b/(r*(r - x)), as in
    !! test_squareplus_dual_no_cancellation.
    type(error_type), allocatable, intent(out) :: error
    real(wp) :: y(1), dy(1), r, x
    integer :: i

    do i = 2, 7
      x = XS(i)
      y = x
      call apply_act_with_deriv(y, ACT_SQUAREPLUS, dy)
      r = sqrt(x*x + B)
      call check(error, dy(1), 0.5_wp*(1.0_wp + x/r), &
                 "squareplus' at x = "//rtoa(x), rel=.true., thr=RTOL)
      if (allocated(error)) return
    end do

    x = -1.0e8_wp
    y = x
    call apply_act_with_deriv(y, ACT_SQUAREPLUS, dy)
    r = sqrt(x*x + B)
    call check(error, dy(1), 0.5_wp*B/(r*(r - x)), &
               "squareplus' lost its value to cancellation", rel=.true., thr=1.0e-12_wp)
  end subroutine

  subroutine test_with_deriv_linear(error)
    !! ACT_LINEAR leaves the signal alone and has derivative 1.
    type(error_type), allocatable, intent(out) :: error
    real(wp) :: y(size(XS)), dy(size(XS))
    integer :: i

    y = XS
    call apply_act_with_deriv(y, ACT_LINEAR, dy)
    do i = 1, size(XS)
      call check(error, y(i), XS(i), "ACT_LINEAR changed component "//itoa(i), thr=0.0_wp)
      if (allocated(error)) return
      call check(error, dy(i), 1.0_wp, "ACT_LINEAR derivative is not 1, component "//itoa(i), &
                 thr=0.0_wp)
      if (allocated(error)) return
    end do
  end subroutine

  subroutine test_with_deriv_dual(error)
    !! The real derivative agrees with what the dual path carries, which is
    !! what the derivative rule of the net relies on.
    type(error_type), allocatable, intent(out) :: error
    type(dual2_n8) :: d(1)
    real(wp) :: y(1), dy(1)
    integer, parameter :: ACTS(2) = [ACT_SOFTPLUS, ACT_SQUAREPLUS]
    integer :: i, a

    do a = 1, size(ACTS)
      do i = 2, 6
        call seed_jet(d(1), XS(i), 1.0_wp, 0.0_wp)
        call apply_act(d, ACTS(a))
        y = XS(i)
        call apply_act_with_deriv(y, ACTS(a), dy)
        call check(error, dy(1), d(1)%v%d(1), act_name(ACTS(a))// &
                   "' differs from the dual path at x = "//rtoa(XS(i)), rel=.true., thr=RTOL)
        if (allocated(error)) return
      end do
    end do
  end subroutine

  subroutine test_vd_dual_second(error)
    !! On a dual signal, `*_vd` returns the derivative as a dual too, and its
    !! tangent is the second derivative. That is what the chain rule one
    !! level up (dual2_n8) builds the Hessian from.
    !!   softplus''   = s*(1 - s),  s = 1/(1 + exp(-x))
    !!   squareplus'' = 0.5*b/(x**2 + b)**1.5
    type(error_type), allocatable, intent(out) :: error
    type(dual1_n8) :: xd, yd, dyd
    real(wp) :: x, s, r
    integer :: i

    do i = 2, 6
      x = XS(i)
      xd = x
      xd%d(1) = 1.0_wp

      call softplus_vd(xd, yd, dyd)
      s = 1.0_wp/(1.0_wp + exp(-x))
      call check(error, dyd%v, s, "softplus' at x = "//rtoa(x), rel=.true., thr=RTOL)
      if (allocated(error)) return
      call check(error, dyd%d(1), s*(1.0_wp - s), "softplus'' at x = "//rtoa(x), &
                 rel=.true., thr=RTOL)
      if (allocated(error)) return

      call squareplus_vd(xd, yd, dyd)
      r = sqrt(x*x + B)
      call check(error, dyd%v, 0.5_wp*(1.0_wp + x/r), "squareplus' at x = "//rtoa(x), &
                 rel=.true., thr=RTOL)
      if (allocated(error)) return
      call check(error, dyd%d(1), 0.5_wp*B/r**3, "squareplus'' at x = "//rtoa(x), &
                 rel=.true., thr=RTOL)
      if (allocated(error)) return
    end do
  end subroutine

  subroutine test_with_deriv_on_duals(error)
    !! apply_act_with_deriv on a dual signal, as the backward sweep one level
    !! down uses it: the activation agrees with apply_act (value lane
    !! exactly, tangent to rounding), and the derivative carries the second
    !! derivative in its tangent.
    !!   softplus''   = s*(1 - s),  s = 1/(1 + exp(-x))
    !!   squareplus'' = 0.5*b/(x**2 + b)**1.5
    type(error_type), allocatable, intent(out) :: error
    type(dual1_n8) :: xa(1), xw(1), dx(1)
    real(wp) :: x, s, r, d1(2), d2(2)
    integer, parameter :: ACTS(2) = [ACT_SOFTPLUS, ACT_SQUAREPLUS]
    integer :: a, i

    do i = 2, 6
      x = XS(i)
      s = 1.0_wp/(1.0_wp + exp(-x))
      r = sqrt(x*x + B)
      d1 = [s, 0.5_wp*(1.0_wp + x/r)]
      d2 = [s*(1.0_wp - s), 0.5_wp*B/r**3]
      do a = 1, size(ACTS)
        xa = x
        xa(1)%d(1) = 1.0_wp
        xw = xa
        call apply_act(xa, ACTS(a))
        call apply_act_with_deriv(xw, ACTS(a), dx)

        call check(error, xw(1)%v, xa(1)%v, act_name(ACTS(a))//" value at x = "//rtoa(x), &
                   thr=0.0_wp)
        if (allocated(error)) return
        call check(error, xw(1)%d(1), xa(1)%d(1), act_name(ACTS(a))// &
                   " tangent at x = "//rtoa(x), rel=.true., thr=RTOL)
        if (allocated(error)) return
        call check(error, dx(1)%v, d1(a), act_name(ACTS(a))//"' at x = "//rtoa(x), &
                   rel=.true., thr=RTOL)
        if (allocated(error)) return
        call check(error, dx(1)%d(1), d2(a), act_name(ACTS(a))//"'' at x = "//rtoa(x), &
                   rel=.true., thr=RTOL)
        if (allocated(error)) return
      end do
    end do

    ! ACT_LINEAR: derivative 1, with nothing in its tangent
    xw = 0.75_wp
    xw(1)%d(1) = 1.0_wp
    call apply_act_with_deriv(xw, ACT_LINEAR, dx)
    call check(error, dx(1)%v, 1.0_wp, "ACT_LINEAR derivative is not 1", thr=0.0_wp)
    if (allocated(error)) return
    call check(error, dx(1)%d(1), 0.0_wp, "ACT_LINEAR derivative has a tangent", thr=0.0_wp)
  end subroutine

  subroutine test_act_from_name(error)
    !! The names a model file can carry, including the spelling and spacing
    !! a hand-edited json is liable to have.
    type(error_type), allocatable, intent(out) :: error

    call one_name(error, 'linear', ACT_LINEAR)
    if (allocated(error)) return
    call one_name(error, 'identity', ACT_LINEAR)
    if (allocated(error)) return
    call one_name(error, 'none', ACT_LINEAR)
    if (allocated(error)) return
    call one_name(error, 'softplus', ACT_SOFTPLUS)
    if (allocated(error)) return
    call one_name(error, 'squareplus', ACT_SQUAREPLUS)
    if (allocated(error)) return

    ! model.json is written by an exporter, not by hand, but the loader
    ! should not be the thing that breaks over a capital letter.
    call one_name(error, 'SquarePlus', ACT_SQUAREPLUS)
    if (allocated(error)) return
    call one_name(error, '  softplus  ', ACT_SOFTPLUS)
  end subroutine

  subroutine test_act_from_name_unknown(error)
    !! An activation this build cannot evaluate has to be caught at load
    !! time: apply_act's only other option is to stop the analysis.
    type(error_type), allocatable, intent(out) :: error
    integer :: act
    logical :: ok

    call act_from_name('gelu', act, ok)
    call check(error, ok, .false., "an unknown activation name was accepted")
    if (allocated(error)) return

    call act_from_name('', act, ok)
    call check(error, ok, .false., "an empty activation name was accepted")
  end subroutine

  subroutine test_act_name_round_trip(error)
    !! act_name is what nn_mlp validates codes with, so it has to name every
    !! code that exists and refuse everything else.
    type(error_type), allocatable, intent(out) :: error
    integer :: act
    logical :: ok

    call check(error, act_name(ACT_LINEAR), "linear", "act_name(ACT_LINEAR)")
    if (allocated(error)) return
    call check(error, act_name(ACT_SOFTPLUS), "softplus", "act_name(ACT_SOFTPLUS)")
    if (allocated(error)) return
    call check(error, act_name(ACT_SQUAREPLUS), "squareplus", "act_name(ACT_SQUAREPLUS)")
    if (allocated(error)) return
    call check(error, act_name(99), "unknown", "act_name of a code that does not exist")
    if (allocated(error)) return

    ! And the names it returns are the names it accepts back.
    call act_from_name(act_name(ACT_SQUAREPLUS), act, ok)
    call check(error, ok .and. act == ACT_SQUAREPLUS, .true., &
               "act_name and act_from_name disagree")
  end subroutine

  ! --- helpers ----------------------------------------------------------

  subroutine seed_jet(d, a0, a1, a2)
    !! One variable carrying the 2-jet (value, first, second derivative)
    !! along seed direction 1. The first derivative is seeded twice, once
    !! in the inner dual and once in the outer one, which is what makes
    !! d%d(1)%d(1) the second derivative along that direction.
    type(dual2_n8), intent(out) :: d
    real(wp), intent(in) :: a0, a1, a2

    d = 0.0_wp
    d%v%v = a0
    d%v%d(1) = a1
    d%d(1)%v = a1
    d%d(1)%d(1) = a2
  end subroutine

  subroutine one_name(error, name, expected)
    type(error_type), allocatable, intent(out) :: error
    character(len=*), intent(in) :: name
    integer, intent(in) :: expected
    integer :: act
    logical :: ok

    call act_from_name(name, act, ok)
    call check(error, ok, .true., "'"//name//"' was rejected")
    if (allocated(error)) return
    call check(error, act, expected, "'"//name//"' mapped to the wrong code")
  end subroutine

  pure function ref_squareplus(x) result(y)
    real(wp), intent(in) :: x
    real(wp) :: y
    y = 0.5_wp*(x + sqrt(x*x + B))
  end function

  pure function itoa(i) result(s)
    integer, intent(in) :: i
    character(len=2) :: s
    write (s, '(i0)') i
  end function

  pure function rtoa(x) result(s)
    real(wp), intent(in) :: x
    character(len=12) :: s
    write (s, '(es12.4)') x
  end function
end module
