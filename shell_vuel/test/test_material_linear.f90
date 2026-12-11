module test_material_linear
  !! Unit tests for the linear shell section law in src/material/linear.fypp. Slot 1 is
  !! a single hard layer, whose 8 strains sit at IDX_HARD in the 13 of the section, with
  !! the soft director idle; slot 3 is the layered sandwich of default_shell_sandwich.json.
  !!
  !! Every expected value is written out here from the closed form rather than
  !! taken from the implementation, so an index slip or a lost thickness factor
  !! in linear.fypp shows up as a failure instead of being reproduced.
  !!
  !! Reference values match fypp_codegen/default_shell_linear.json, the file
  !! fypp bakes slot 1's parameters in from -- the justfile's test recipe pins
  !! the default manifest from any invocation directory. load() no longer
  !! reads a file at all, so there is nothing left to override per test; if
  !! default_shell_linear.json's values ever change, update these too.
  use testdrive, only: new_unittest, unittest_type, error_type, check, test_failed
  use material_base, only: wp, nsec, IDX_HARD
  use material_linear, only: linear_shell_t
  implicit none
  private
  public :: collect_material_linear

  real(wp), parameter :: EMOD_R   = 2.0685e7_wp
  real(wp), parameter :: NU_R     = 0.3_wp
  real(wp), parameter :: RHO_R    = 1.0e3_wp
  real(wp), parameter :: T_R      = 0.03_wp
  real(wp), parameter :: KAPPAS_R = 0.8333333333_wp

  ! Relative tolerance: the section stiffnesses reach ~1e7, so an absolute
  ! threshold would be either meaningless or over-strict depending on the term.
  real(wp), parameter :: RTOL = 1.0e-9_wp
  integer, parameter :: H(8) = IDX_HARD

contains

  subroutine collect_material_linear(testsuite)
    type(unittest_type), allocatable, intent(out) :: testsuite(:)

    testsuite = [ &
      new_unittest("load-ok", test_load_ok), &
      new_unittest("load-unknown-slot", test_load_unknown_slot), &
      new_unittest("abd-stiffnesses", test_abd_stiffnesses), &
      new_unittest("response-membrane", test_response_membrane), &
      new_unittest("response-bending-shear", test_response_bending_shear), &
      new_unittest("response-general", test_response_general), &
      new_unittest("response-symmetry-and-superposition", test_response_linearity), &
      new_unittest("response-zero-strain", test_response_zero_strain), &
      new_unittest("response-leaves-statevars", test_response_leaves_statevars), &
      new_unittest("initial-stiffness", test_initial_stiffness), &
      new_unittest("c0-times", test_c0_times), &
      new_unittest("wave-speed", test_wave_speed), &
      new_unittest("sandwich-section", test_sandwich_section) &
      ]
  end subroutine

  ! --- tests ------------------------------------------------------------

  subroutine test_c0_times(error)
    !! The product with c0 is the full one.
    type(error_type), allocatable, intent(out) :: error
    type(linear_shell_t) :: m
    real(wp), parameter :: X(nsec) = [1.0_wp, -2.0_wp, 3.0_wp, -5.0_wp, 7.0_wp, -11.0_wp, 13.0_wp, -17.0_wp, &
                                      19.0_wp, -23.0_wp, 29.0_wp, -31.0_wp, 37.0_wp]
    real(wp) :: y(nsec)

    call make_mat(m, error, 3)
    if (allocated(error)) return
    call m%c0_times(X, y)
    call check(error, maxval(abs(y - matmul(m%c0, X))) <= RTOL*maxval(abs(y)), .true., &
               "c0_times differs from matmul(c0, x)")
  end subroutine

  subroutine test_load_ok(error)
    !! The compiled-in slot-1 parameters round-trip into the instance, and
    !! the model declares itself history-free.
    type(error_type), allocatable, intent(out) :: error
    type(linear_shell_t) :: m

    call make_mat(m, error)
    if (allocated(error)) return

    call check(error, m%emod, EMOD_R, "emod not taken from compiled-in slot 1", rel=.true., thr=RTOL)
    if (allocated(error)) return
    call check(error, m%nu, NU_R, "nu not taken from compiled-in slot 1", rel=.true., thr=RTOL)
    if (allocated(error)) return
    call check(error, m%rho, RHO_R, "rho not taken from compiled-in slot 1", rel=.true., thr=RTOL)
    if (allocated(error)) return
    call check(error, m%t, T_R, "t not taken from compiled-in slot 1", rel=.true., thr=RTOL)
    if (allocated(error)) return
    call check(error, m%kappaS, KAPPAS_R, "kappaS not taken from compiled-in slot 1", rel=.true., thr=RTOL)
    if (allocated(error)) return
    call check(error, m%nstatev, 0, "linear model must not request state variables")
  end subroutine

  subroutine test_load_unknown_slot(error)
    !! A slot number fypp did not compile parameters in for is reported, not
    !! silently accepted.
    type(error_type), allocatable, intent(out) :: error
    type(linear_shell_t) :: m
    character(len=:), allocatable :: msg
    logical :: ok

    call m%load(99, ok, msg)

    call check(error, ok, .false., "load must fail on a slot with no compiled-in parameters")
    if (allocated(error)) return
    call check(error, index(msg, 'no compiled-in parameters') > 0, .true., &
               "message should say so, got: "//trim(msg))
  end subroutine

  subroutine test_abd_stiffnesses(error)
    !! Thickness integration: A ~ t, D ~ t^3/12, transverse shear ~ kappaS G t.
    type(error_type), allocatable, intent(out) :: error
    type(linear_shell_t) :: m
    real(wp) :: g, a11, d11

    call make_mat(m, error)
    if (allocated(error)) return

    g   = EMOD_R / (2.0_wp * (1.0_wp + NU_R))
    a11 = EMOD_R * T_R / (1.0_wp - NU_R * NU_R)
    d11 = a11 * T_R * T_R / 12.0_wp

    call check(error, c8(m,1,1), a11, "A11", rel=.true., thr=RTOL)
    if (allocated(error)) return
    call check(error, c8(m,1,2), NU_R * a11, "A12", rel=.true., thr=RTOL)
    if (allocated(error)) return
    call check(error, c8(m,3,3), g * T_R, "A66", rel=.true., thr=RTOL)
    if (allocated(error)) return
    call check(error, c8(m,4,4), d11, "D11", rel=.true., thr=RTOL)
    if (allocated(error)) return
    call check(error, c8(m,4,5), NU_R * d11, "D12", rel=.true., thr=RTOL)
    if (allocated(error)) return
    call check(error, c8(m,6,6), g * T_R**3 / 12.0_wp, "D66", rel=.true., thr=RTOL)
    if (allocated(error)) return
    call check(error, c8(m,7,7), KAPPAS_R * g * T_R, "Ashr", rel=.true., thr=RTOL)
    if (allocated(error)) return
    ! gref only feeds the drilling penalty, but a wrong value silently detunes it.
    call check(error, m%gref, g, "gref must be the shear modulus", rel=.true., thr=RTOL)
  end subroutine

  subroutine test_response_membrane(error)
    !! Pure membrane stretch in x: transverse normal force couples through nu,
    !! nothing bends and nothing shears.
    type(error_type), allocatable, intent(out) :: error
    type(linear_shell_t) :: m
    real(wp) :: eps(8), sig(8), sv0(1), sv1(1)
    real(wp), parameter :: e = 1.0e-3_wp
    integer :: i

    call make_mat(m, error)
    if (allocated(error)) return

    eps = 0.0_wp ; eps(1) = e
    sv0 = 0.0_wp ; sv1 = 0.0_wp
    call resp(m, eps, sv0, sv1, sig, 1.0e-7_wp)

    call check(error, sig(1), c8(m,1,1) * e, "N_xx", rel=.true., thr=RTOL)
    if (allocated(error)) return
    call check(error, sig(2), c8(m,1,2) * e, "N_yy (nu coupling)", rel=.true., thr=RTOL)
    if (allocated(error)) return
    do i = 3, 8
      call check(error, sig(i), 0.0_wp, "component "//itoa(i)//" must vanish for pure eps_xx", &
                 thr=RTOL)
      if (allocated(error)) return
    end do
  end subroutine

  subroutine test_response_bending_shear(error)
    !! Curvature and transverse shear feed only the bending and shear blocks:
    !! the symmetric section has no membrane-bending coupling (B = 0).
    type(error_type), allocatable, intent(out) :: error
    type(linear_shell_t) :: m
    real(wp) :: eps(8), sig(8), sv0(1), sv1(1)
    real(wp), parameter :: k = 2.0e-4_wp, gam = 3.0e-4_wp
    integer :: i

    call make_mat(m, error)
    if (allocated(error)) return

    eps = 0.0_wp ; eps(4) = k ; eps(7) = gam
    sv0 = 0.0_wp ; sv1 = 0.0_wp
    call resp(m, eps, sv0, sv1, sig, 1.0e-7_wp)

    do i = 1, 3
      call check(error, sig(i), 0.0_wp, "membrane component "//itoa(i)// &
                 " must vanish (no membrane-bending coupling)", thr=RTOL)
      if (allocated(error)) return
    end do
    call check(error, sig(4), c8(m,4,4) * k, "M_xx", rel=.true., thr=RTOL)
    if (allocated(error)) return
    call check(error, sig(5), c8(m,4,5) * k, "M_yy (nu coupling)", rel=.true., thr=RTOL)
    if (allocated(error)) return
    call check(error, sig(6), 0.0_wp, "M_xy", thr=RTOL)
    if (allocated(error)) return
    call check(error, sig(7), c8(m,7,7) * gam, "Q_xz", rel=.true., thr=RTOL)
    if (allocated(error)) return
    call check(error, sig(8), 0.0_wp, "Q_yz", thr=RTOL)
  end subroutine

  subroutine test_response_general(error)
    !! Fully populated strain vector, term by term against the closed form.
    !! Catches index swaps that the single-block tests above cannot see.
    type(error_type), allocatable, intent(out) :: error
    type(linear_shell_t) :: m
    real(wp) :: eps(8), sig(8), ref(8), sv0(1), sv1(1)
    integer :: i

    call make_mat(m, error)
    if (allocated(error)) return

    eps = [ 1.0e-3_wp, -2.0e-3_wp, 5.0e-4_wp, &
            2.0e-4_wp,  3.0e-4_wp, -1.0e-4_wp, &
            4.0e-4_wp, -6.0e-4_wp ]
    sv0 = 0.0_wp ; sv1 = 0.0_wp
    call resp(m, eps, sv0, sv1, sig, 1.0e-7_wp)

    ref(1) = c8(m,1,1) * eps(1) + c8(m,1,2) * eps(2)
    ref(2) = c8(m,1,2) * eps(1) + c8(m,1,1) * eps(2)
    ref(3) = c8(m,3,3) * eps(3)
    ref(4) = c8(m,4,4) * eps(4) + c8(m,4,5) * eps(5)
    ref(5) = c8(m,4,5) * eps(4) + c8(m,4,4) * eps(5)
    ref(6) = c8(m,6,6) * eps(6)
    ref(7) = c8(m,7,7) * eps(7)
    ref(8) = c8(m,7,7) * eps(8)

    do i = 1, 8
      call check(error, sig(i), ref(i), "resultant "//itoa(i), rel=.true., thr=RTOL)
      if (allocated(error)) return
    end do
  end subroutine

  subroutine test_response_linearity(error)
    !! Two defining properties of an elastic section law: the response is
    !! linear in the strain, and the tangent it implies is symmetric.
    type(error_type), allocatable, intent(out) :: error
    type(linear_shell_t) :: m
    real(wp) :: e1(8), e2(8), s1(8), s2(8), sc(8), sv0(1), sv1(1)
    real(wp), parameter :: a = 2.5_wp, b = -0.75_wp
    real(wp), parameter :: dt = 1.0e-7_wp
    integer :: i

    call make_mat(m, error)
    if (allocated(error)) return
    sv0 = 0.0_wp ; sv1 = 0.0_wp

    e1 = [ 1.0e-3_wp, 2.0e-4_wp, -5.0e-4_wp, 1.0e-4_wp, &
          -2.0e-4_wp, 3.0e-4_wp,  7.0e-4_wp, 1.0e-4_wp ]
    e2 = [-4.0e-4_wp, 8.0e-4_wp,  1.0e-3_wp, -3.0e-4_wp, &
           5.0e-4_wp, 2.0e-4_wp, -1.0e-4_wp, 6.0e-4_wp ]

    call resp(m, e1, sv0, sv1, s1, dt)
    call resp(m, e2, sv0, sv1, s2, dt)
    call resp(m, a * e1 + b * e2, sv0, sv1, sc, dt)

    do i = 1, 8
      call check(error, sc(i), a * s1(i) + b * s2(i), &
                 "superposition violated in component "//itoa(i), rel=.true., thr=1.0e-8_wp)
      if (allocated(error)) return
    end do

    ! C(1,2) from a unit eps_yy vs C(2,1) from a unit eps_xx.
    e1 = 0.0_wp ; e1(1) = 1.0_wp
    e2 = 0.0_wp ; e2(2) = 1.0_wp
    call resp(m, e1, sv0, sv1, s1, dt)
    call resp(m, e2, sv0, sv1, s2, dt)
    call check(error, s1(2), s2(1), "membrane tangent is not symmetric", rel=.true., thr=RTOL)
    if (allocated(error)) return

    e1 = 0.0_wp ; e1(4) = 1.0_wp
    e2 = 0.0_wp ; e2(5) = 1.0_wp
    call resp(m, e1, sv0, sv1, s1, dt)
    call resp(m, e2, sv0, sv1, s2, dt)
    call check(error, s1(5), s2(4), "bending tangent is not symmetric", rel=.true., thr=RTOL)
  end subroutine

  subroutine test_response_zero_strain(error)
    !! No residual stress: the undeformed section carries nothing.
    type(error_type), allocatable, intent(out) :: error
    type(linear_shell_t) :: m
    real(wp) :: eps(8), sig(8), sv0(1), sv1(1)
    integer :: i

    call make_mat(m, error)
    if (allocated(error)) return

    eps = 0.0_wp ; sv0 = 0.0_wp ; sv1 = 0.0_wp
    sig = 1.0_wp ! poison, so an untouched intent(out) would be caught
    call resp(m, eps, sv0, sv1, sig, 1.0e-7_wp)

    do i = 1, 8
      call check(error, sig(i), 0.0_wp, "resultant "//itoa(i)//" must vanish at zero strain", &
                 thr=0.0_wp)
      if (allocated(error)) return
    end do
  end subroutine

  subroutine test_response_leaves_statevars(error)
    !! nstatev = 0, so the state array handed in by the element must come back
    !! untouched -- the elastic law owns no history.
    type(error_type), allocatable, intent(out) :: error
    type(linear_shell_t) :: m
    real(wp) :: eps(8), sig(8), sv0(3), sv1(3)
    real(wp), parameter :: sentinel(3) = [11.0_wp, 22.0_wp, 33.0_wp]
    integer :: i

    call make_mat(m, error)
    if (allocated(error)) return

    eps = 1.0e-3_wp
    sv0 = [1.0_wp, 2.0_wp, 3.0_wp]
    sv1 = sentinel
    call resp(m, eps, sv0, sv1, sig, 1.0e-7_wp)

    do i = 1, size(sv1)
      call check(error, sv1(i), sentinel(i), "state variable "//itoa(i)//" was modified", &
                 thr=0.0_wp)
      if (allocated(error)) return
    end do
  end subroutine

  subroutine test_initial_stiffness(error)
    !! c0 is the matrix the response multiplies with: symmetric, and c0*eps
    !! equals the response for a fully populated strain vector, so a missing
    !! or misplaced entry shows up in at least one component.
    type(error_type), allocatable, intent(out) :: error
    type(linear_shell_t) :: m
    real(wp) :: eps(8), sig(8), c0eps(8), sv0(1), sv1(1)
    integer :: i, j

    call make_mat(m, error)
    if (allocated(error)) return

    do j = 1, 8
      do i = j + 1, 8
        call check(error, c8(m, i, j), c8(m, j, i), &
                   "c0("//itoa(i)//","//itoa(j)//") is not symmetric", thr=0.0_wp)
        if (allocated(error)) return
      end do
    end do

    eps = [ 1.0e-3_wp, -2.0e-3_wp, 5.0e-4_wp, &
            2.0e-4_wp,  3.0e-4_wp, -1.0e-4_wp, &
            4.0e-4_wp, -6.0e-4_wp ]
    sv0 = 0.0_wp ; sv1 = 0.0_wp
    call resp(m, eps, sv0, sv1, sig, 1.0e-7_wp)
    c0eps = matmul(c8m(m), eps)

    do i = 1, 8
      call check(error, c0eps(i), sig(i), "c0*eps disagrees with the response in "// &
                 "component "//itoa(i), rel=.true., thr=RTOL)
      if (allocated(error)) return
    end do
  end subroutine

  subroutine test_wave_speed(error)
    !! Plane-stress dilatational wave speed, which sets dtimeStable.
    type(error_type), allocatable, intent(out) :: error
    type(linear_shell_t) :: m
    real(wp) :: c, c_half

    call make_mat(m, error)
    if (allocated(error)) return

    c = m%wave_speed()
    call check(error, c, sqrt(EMOD_R / (RHO_R * (1.0_wp - NU_R * NU_R))), &
               "wave speed", rel=.true., thr=RTOL)
    if (allocated(error)) return
    call check(error, c > 0.0_wp, .true., "wave speed must be positive")
    if (allocated(error)) return

    call make_mat(m, error, 3)
    if (allocated(error)) return
    ! The stiffest layer of the sandwich
    call check(error, m%wave_speed(), sqrt(2.0685e7_wp / (1.0e3_wp * (1.0_wp - NU_R * NU_R))), &
               "wave speed of the sandwich", rel=.true., thr=RTOL)
  end subroutine

  ! --- helpers ----------------------------------------------------------

  subroutine make_mat(m, error, slot)
    !! Load `m` from a compiled-in linear slot, 1 by default. Sets `error` if
    !! the load itself fails, so the caller can bail out before touching `m`.
    type(linear_shell_t), intent(out) :: m
    type(error_type), allocatable, intent(out) :: error
    integer, intent(in), optional :: slot
    character(len=:), allocatable :: msg
    logical :: ok
    integer :: s

    s = 1
    if (present(slot)) s = slot
    call m%load(s, ok, msg)
    if (.not. ok) call test_failed(error, "load failed on the compiled-in slot: "//trim(msg))
  end subroutine

  pure function c8(m, i, j) result(c)
    !! Entry of c0 in the 8 strains of a single director shell.
    type(linear_shell_t), intent(in) :: m
    integer, intent(in) :: i, j
    real(wp) :: c

    c = m%c0(H(i), H(j))
  end function

  pure function c8m(m) result(c)
    type(linear_shell_t), intent(in) :: m
    real(wp) :: c(8, 8)

    c = m%c0(H, H)
  end function

  subroutine resp(m, eps8, sv0, sv1, sig8, dtime)
    !! The response to the 8 strains of a single director shell, with every other
    !! strain zero. The soft director must stay without resultants.
    type(linear_shell_t), intent(in) :: m
    real(wp), intent(in) :: eps8(8), sv0(:), dtime
    real(wp), intent(inout) :: sv1(:)
    real(wp), intent(out) :: sig8(8)
    real(wp) :: eps(nsec), sig(nsec)
    logical :: idle(nsec)

    eps = 0.0_wp
    eps(H) = eps8
    call m%response(eps, sv0, sv1, sig, dtime)
    sig8 = sig(H)
    idle = .true.
    idle(H) = .false.
    if (any(idle .and. sig /= 0.0_wp)) sig8 = huge(1.0_wp)
  end subroutine

  subroutine test_sandwich_section(error)
    !! Slot 3: layers 1 and 5 of 6 are soft. The totals come from the layers: membrane
    !! stiffness, thickness, mean density and the symmetry and signs of c0.
    type(error_type), allocatable, intent(out) :: error
    type(linear_shell_t) :: m
    real(wp), parameter :: EH = 2.0685e7_wp, ES = 2.0685e5_wp, TH = 0.006_wp, TS = 0.004_wp
    real(wp) :: a11
    integer :: i, j

    call make_mat(m, error, 3)
    if (allocated(error)) return
    a11 = (4.0_wp*EH*TH + 2.0_wp*ES*TS)/(1.0_wp - NU_R*NU_R)
    call check(error, m%c0(1, 1), a11, "A11 of the layers", rel=.true., thr=RTOL)
    if (allocated(error)) return
    call check(error, m%c0(1, 2), NU_R*a11, "A12 of the layers", rel=.true., thr=RTOL)
    if (allocated(error)) return
    call check(error, m%t, 4.0_wp*TH + 2.0_wp*TS, "thickness", rel=.true., thr=RTOL)
    if (allocated(error)) return
    call check(error, m%rho*m%t, 4.0_wp*TH*1.0e3_wp + 2.0_wp*TS*500.0_wp, "mass per area", rel=.true., thr=RTOL)
    if (allocated(error)) return
    call check(error, all(m%rinertia > 0.0_wp), .true., "rotary inertias")
    if (allocated(error)) return
    do j = 1, nsec
      call check(error, m%c0(j, j) > 0.0_wp, .true., "the diagonal of c0 is not positive")
      if (allocated(error)) return
      do i = j + 1, nsec
        call check(error, m%c0(i, j), m%c0(j, i), "c0 is not symmetric", thr=0.0_wp)
        if (allocated(error)) return
      end do
    end do
    ! The shear of the two directors couples only through the soft layers
    call check(error, abs(m%c0(10, 12)) > 0.0_wp, .true., "the directors do not couple")
  end subroutine

  pure function itoa(i) result(s)
    integer, intent(in) :: i
    character(len=2) :: s
    write(s, '(i0)') i
  end function
end module
