module test_transform
  !! Unit tests for src/transform.f90.
  !!
  !! The nondimensionalization is one line of arithmetic on one slice of
  !! the strain vector, and getting the slice wrong is invisible: the model
  !! still loads, the response is still smooth, and every number is merely
  !! wrong by a factor of the thickness. So the slice is pinned here
  !! component by component, against the convention the training side uses
  !! in `HyperelasticPANN.eps_nd` (a 0-based `eps[3:6]`, which is 4:6 here).
  use testdrive, only: new_unittest, unittest_type, error_type, check
  use kinds, only: wp
  use transform, only: nondimensionalize_gl_eps, ENCODE, DECODE
  use forward_ad, only: dual1_n8, assignment(=)
  implicit none
  private
  public :: collect_transform

  real(wp), parameter :: T = 0.05_wp
  real(wp), parameter :: RTOL = 1.0e-14_wp

  ! Distinguishable entries, so a shifted slice cannot land on an equal
  ! neighbour.
  real(wp), parameter :: EPS(8) = [ &
    1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp, 5.0_wp, 6.0_wp, 7.0_wp, 8.0_wp]

contains

  subroutine collect_transform(testsuite)
    type(unittest_type), allocatable, intent(out) :: testsuite(:)
    testsuite = [ &
      new_unittest("encode-scales-the-curvatures-only", test_encode), &
      new_unittest("decode-inverts-encode", test_roundtrip), &
      new_unittest("zero-maps-to-zero", test_zero), &
      new_unittest("derivatives-are-carried", test_derivative) &
      ]
  end subroutine

  subroutine test_encode(error)
    !! Entries 4:6 are the curvatures, which carry 1/length; the other five
    !! are already dimensionless and must come through untouched.
    type(error_type), allocatable, intent(out) :: error
    type(dual1_n8) :: x(8), y(8)
    real(wp) :: expected
    integer :: i

    call seed(x, EPS)
    call nondimensionalize_gl_eps(x, y, T, mode=ENCODE)

    do i = 1, 8
      expected = EPS(i)
      if (i >= 4 .and. i <= 6) expected = EPS(i)*T
      call check(error, y(i)%v, expected, &
                 "entry "//itoa(i)//" was scaled by the wrong power of t", &
                 rel=.true., thr=RTOL)
      if (allocated(error)) return
    end do
  end subroutine

  subroutine test_roundtrip(error)
    type(error_type), allocatable, intent(out) :: error
    type(dual1_n8) :: x(8), y(8), z(8)
    integer :: i

    call seed(x, EPS)
    call nondimensionalize_gl_eps(x, y, T, mode=ENCODE)
    call nondimensionalize_gl_eps(y, z, T, mode=DECODE)

    do i = 1, 8
      call check(error, z(i)%v, EPS(i), &
                 "entry "//itoa(i)//" did not survive encode then decode", &
                 rel=.true., thr=RTOL)
      if (allocated(error)) return
    end do
  end subroutine

  subroutine test_zero(error)
    !! The scaling is linear, so the undeformed state has to be a fixed
    !! point of it -- which is what lets the potential's normalization
    !! terms be measured at zero net input.
    type(error_type), allocatable, intent(out) :: error
    type(dual1_n8) :: x(8), y(8)
    real(wp) :: zero(8)

    zero = 0.0_wp
    call seed(x, zero)
    call nondimensionalize_gl_eps(x, y, T, mode=ENCODE)

    call check(error, all(y%v == 0.0_wp), .true., &
               "zero strain must encode to zero net input")
  end subroutine

  subroutine test_derivative(error)
    !! The scaling sits inside the differentiated expression, so the
    !! resultants pick up their thickness factor from here by the chain
    !! rule. Seeding every component and reading the first derivative back
    !! is what checks that.
    type(error_type), allocatable, intent(out) :: error
    type(dual1_n8) :: x(8), y(8)
    real(wp) :: expected
    integer :: i

    call seed(x, EPS)
    do i = 1, 8
      x(i)%d(1) = 1.0_wp
    end do

    call nondimensionalize_gl_eps(x, y, T, mode=ENCODE)

    do i = 1, 8
      expected = 1.0_wp
      if (i >= 4 .and. i <= 6) expected = T
      call check(error, y(i)%d(1), expected, &
                 "d(encode)/d(eps) is wrong for entry "//itoa(i), &
                 rel=.true., thr=RTOL)
      if (allocated(error)) return
    end do
  end subroutine

  ! --- helpers ----------------------------------------------------------

  subroutine seed(x, v)
    type(dual1_n8), intent(out) :: x(8)
    real(wp), intent(in) :: v(8)
    integer :: i

    do i = 1, 8
      x(i) = v(i)
    end do
  end subroutine

  pure function itoa(i) result(s)
    integer, intent(in) :: i
    character(len=:), allocatable :: s
    character(len=16) :: buf

    write (buf, '(i0)') i
    s = trim(buf)
  end function
end module
