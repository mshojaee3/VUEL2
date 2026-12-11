module test_shell4_core
  !! Unit tests for src/element/shell4_core.fypp: the update of the nodal
  !! rotations, and the strains and forces of the element with its two directors, with the
  !! linear sandwich section of slot 3 (slot 1 has a hard director only). Equation numbers
  !! refer to the element documentation.
  use testdrive, only: new_unittest, unittest_type, error_type, check, test_failed
  use kinds, only: wp
  use material_linear, only: linear_shell_t
  use element_shell4_core, only: update_rotations, shell4_force, shell4_work_t, nsvars_required, &
                                 nsv_per_ip, nIP, nEps, nNodes, nDofNode, nDimSpace, nDir, iRot, DRILL_SCALE, &
                                 lumped_nodal_mass, rotary_scale, quad_area, DAMP_TRANS, DAMP_ROT, CWAVE_SAFETY
  implicit none
  private
  public :: collect_shell4_core

  !> Rounding-level bounds that hold in both precisions, relative to epsilon
  real(wp), parameter :: TOL_EXACT = 200.0_wp*epsilon(1.0_wp)
  !> The same, for strains after many operations, and with coordinates of order one
  real(wp), parameter :: TOL_STRAIN = 2000.0_wp*epsilon(1.0_wp)
  !> Central differences, relative to the element size for translations. The
  !> truncation error goes with the step squared and grows as the deformation
  !> shrinks, hence the factor on the step.
  real(wp), parameter :: STEP_FD = 0.1_wp*epsilon(1.0_wp)**(1.0_wp/3.0_wp)
  real(wp), parameter :: TOL_FD = 1000.0_wp*epsilon(1.0_wp)**(2.0_wp/3.0_wp)
  !> Rayleigh-beta coefficient and time increment of the damped calls
  real(wp), parameter :: BETA_TEST = 2.0e-5_wp, DTIME_TEST = 1.0e-4_wp

  !> Flat quad in its own plane. G_zeta1 at the centre is along the first axis,
  !> so these coordinates are the local coordinates of (17.3).
  real(wp), parameter :: QUAD_SIZE = 0.2_wp
  real(wp), parameter :: XLOC(2, nNodes) = QUAD_SIZE*reshape([0.0_wp, 0.0_wp, 1.0_wp, 0.1_wp, &
                                                              1.2_wp, 0.9_wp, -0.1_wp, 1.0_wp], [2, nNodes])
  !> Its orientation, as a rotation vector, and its offset
  real(wp), parameter :: ORIENT(nDimSpace) = [0.5_wp, -0.8_wp, 0.3_wp]
  real(wp), parameter :: OFFSET(nDimSpace) = [1.0_wp, -2.0_wp, 0.5_wp]
  !> Superposed rigid motion
  real(wp), parameter :: RIGID_ROT(nDimSpace) = [0.7_wp, -0.4_wp, 1.1_wp]
  real(wp), parameter :: RIGID_SHIFT(nDimSpace) = [0.01_wp, -0.02_wp, 0.03_wp]

contains

  subroutine collect_shell4_core(testsuite)
    type(unittest_type), allocatable, intent(out) :: testsuite(:)

    testsuite = [ &
      new_unittest("rotation-from-zero", test_rotation_from_zero), &
      new_unittest("rotation-from-the-left", test_rotation_from_the_left), &
      new_unittest("rotation-angles", test_rotation_angles), &
      new_unittest("rotation-independent-nodes", test_rotation_independent_nodes), &
      new_unittest("rotation-orthonormalize", test_rotation_orthonormalize), &
      new_unittest("element-zero-strain", test_element_zero_strain), &
      new_unittest("element-ignores-du-at-kinc-0", test_element_ignores_du_at_kinc_0), &
      new_unittest("element-rigid-two-axes", test_element_rigid_two_axes), &
      new_unittest("element-objectivity", test_element_objectivity), &
      new_unittest("element-self-equilibrium", test_element_self_equilibrium), &
      new_unittest("element-drilling-moment", test_element_drilling_moment), &
      new_unittest("element-drilling-angle", test_element_drilling_angle), &
      new_unittest("element-drilling-stretch", test_element_drilling_stretch), &
      new_unittest("element-energy-gradient", test_element_energy_gradient), &
      new_unittest("element-against-the-note", test_element_against_the_note), &
      new_unittest("element-beta-against-the-note", test_element_beta_against_the_note), &
      new_unittest("element-beta-rigid-motion", test_element_beta_rigid_motion), &
      new_unittest("element-beta-self-equilibrium", test_element_beta_self_equilibrium), &
      new_unittest("element-beta-dissipates", test_element_beta_dissipates), &
      new_unittest("element-beta-forces-only", test_element_beta_forces_only), &
      new_unittest("element-beta-zero-dtime", test_element_beta_zero_dtime), &
      new_unittest("mass-against-the-note", test_mass_against_the_note), &
      new_unittest("mass-characteristic-length", test_mass_characteristic_length), &
      new_unittest("mass-scale-limits", test_mass_scale_limits), &
      new_unittest("mass-in-the-damping", test_mass_in_the_damping), &
      new_unittest("stable-time-step", test_stable_time_step) &
      ]
  end subroutine

  subroutine test_rotation_from_zero(error)
    !! Zero increments leave the zero state, the initial R = I, unchanged, also
    !! in an increment that re-orthonormalizes.
    type(error_type), allocatable, intent(out) :: error
    real(wp) :: du(nDofNode, nNodes), rbar(nDimSpace, nDimSpace, nNodes, nDir)

    du = 0.0_wp
    rbar = 0.0_wp
    call update_rotations(du, 1, rbar)
    call check(error, all(rbar == 0.0_wp), .true., "zero increment changed R = I")
    if (allocated(error)) return
    call update_rotations(du, 1000, rbar)
    call check(error, all(rbar == 0.0_wp), .true., "correction changed R = I")
  end subroutine

  subroutine test_rotation_from_the_left(error)
    !! Two increments about different axes compose as exp(dphi2) exp(dphi1).
    type(error_type), allocatable, intent(out) :: error
    real(wp) :: du(nDofNode, nNodes), rbar(nDimSpace, nDimSpace, nNodes, nDir)
    real(wp) :: dphi1(nDimSpace), dphi2(nDimSpace), expected(nDimSpace, nDimSpace)

    dphi1 = [0.3_wp, 0.0_wp, 0.0_wp]
    dphi2 = [0.0_wp, 0.2_wp, 0.0_wp]
    rbar = 0.0_wp
    call set_increment(du, dphi1)
    call update_rotations(du, 1, rbar)
    call set_increment(du, dphi2)
    call update_rotations(du, 2, rbar)

    expected = matmul(rotation(dphi2), rotation(dphi1))
    call check(error, maxval(abs(identity() + rbar(:, :, 1, 2) - expected)) < TOL_EXACT, .true., &
               "rotations are not composed from the left")
    if (allocated(error)) return
    call check(error, all(rbar(:, :, :, 1) == rbar(:, :, :, 2)), .true., "the directors differ for one increment")
    if (allocated(error)) return
    ! The order matters, so the check above tells left from right
    expected = matmul(rotation(dphi1), rotation(dphi2))
    call check(error, maxval(abs(identity() + rbar(:, :, 1, 2) - expected)) > 1.0e-3_wp, .true., &
               "test increments commute")
  end subroutine

  subroutine test_rotation_angles(error)
    !! Exact on both sides of the switch to the series for the coefficients.
    type(error_type), allocatable, intent(out) :: error
    real(wp), parameter :: ANGLES(6) = [1.0e-6_wp, 1.0e-3_wp, 0.9e-2_wp, 1.1e-2_wp, 0.1_wp, 2.0_wp]
    real(wp), parameter :: AXIS(nDimSpace) = [2.0_wp, -1.0_wp, 2.0_wp]/3.0_wp
    real(wp) :: du(nDofNode, nNodes), rbar(nDimSpace, nDimSpace, nNodes, nDir)
    integer :: i

    do i = 1, size(ANGLES)
      rbar = 0.0_wp
      call set_increment(du, ANGLES(i)*AXIS)
      call update_rotations(du, 1, rbar)
      call check(error, maxval(abs(identity() + rbar(:, :, 1, 2) - rotation(ANGLES(i)*AXIS))) < TOL_EXACT, &
                 .true., "wrong rotation for this angle")
      if (allocated(error)) return
    end do
  end subroutine

  subroutine test_rotation_independent_nodes(error)
    !! Each node and each director takes its own increment, from components 4:6 (hard)
    !! and 7:9 (soft) of du.
    type(error_type), allocatable, intent(out) :: error
    real(wp) :: du(nDofNode, nNodes), rbar(nDimSpace, nDimSpace, nNodes, nDir), dphi(nDimSpace)
    integer :: node, k

    du = 100.0_wp
    do node = 1, nNodes
      do k = 1, nDir
        du(iRot(k):iRot(k)+2, node) = real(node + 4*k, wp)*[0.01_wp, -0.02_wp, 0.03_wp]
      end do
    end do
    rbar = 0.0_wp
    call update_rotations(du, 1, rbar)
    do node = 1, nNodes
      do k = 1, nDir
        dphi = du(iRot(k):iRot(k)+2, node)
        call check(error, maxval(abs(identity() + rbar(:, :, node, k) - rotation(dphi))) < TOL_EXACT, &
                   .true., "wrong rotation at this node")
        if (allocated(error)) return
      end do
    end do
  end subroutine

  subroutine test_rotation_orthonormalize(error)
    !! An orthogonality error is left alone between corrections, and reduced to
    !! second order by one.
    type(error_type), allocatable, intent(out) :: error
    real(wp), parameter :: ERR = 1.0e-3_wp
    real(wp) :: du(nDofNode, nNodes), rbar(nDimSpace, nDimSpace, nNodes, nDir), before(nDimSpace, nDimSpace, nNodes, nDir)
    real(wp) :: r(nDimSpace, nDimSpace)
    integer :: node, k

    du = 0.0_wp
    do k = 1, nDir
      do node = 1, nNodes
        rbar(:, :, node, k) = rotation([0.4_wp, -0.2_wp, 0.5_wp]) - identity() + ERR*identity()
      end do
    end do
    before = rbar

    call update_rotations(du, 999, rbar)
    call check(error, all(rbar == before), .true., &
               "the state was corrected in an increment without correction")
    if (allocated(error)) return
    r = identity() + rbar(:, :, 1, 1)
    call check(error, defect(r) > ERR, .true., "test state has no orthogonality error")
    if (allocated(error)) return

    call update_rotations(du, 1000, rbar)
    do k = 1, nDir
      do node = 1, nNodes
        r = identity() + rbar(:, :, node, k)
        call check(error, defect(r) < 10.0_wp*ERR*ERR, .true., "orthogonality error was not reduced")
        if (allocated(error)) return
      end do
    end do
  end subroutine

  ! --- element -------------------------------------------------------------

  subroutine test_element_zero_strain(error)
    !! Strains, resultants, forces and energy are zero in the initial state, also
    !! on a warped element, where (17.1) does not hold.
    type(error_type), allocatable, intent(out) :: error
    type(linear_shell_t) :: m
    real(wp) :: x_ref(nDimSpace, nNodes), u(nDofNode, nNodes), f(nDofNode, nNodes), e
    real(wp), allocatable :: sv(:)
    integer :: shape_kind

    call make_mat(m, error)
    if (allocated(error)) return
    u = 0.0_wp
    do shape_kind = 1, 2
      x_ref = quad(warped=shape_kind == 2)
      call new_state(m, sv)
      call element(x_ref, u, u, m, sv, 1, f, e, error)
      if (allocated(error)) return
      call check(error, all(sv == 0.0_wp), .true., "strains or rotations are not zero initially")
      if (allocated(error)) return
      call check(error, all(f == 0.0_wp) .and. e == 0.0_wp, .true., "forces or energy are not zero initially")
      if (allocated(error)) return
    end do
  end subroutine

  subroutine test_element_ignores_du_at_kinc_0(error)
    !! At kinc = 0, Abaqus can pass unrelated values in du(4:9), such as 1 or the
    !! coordinates of the centre of mass. The rotations and the strains stay zero.
    type(error_type), allocatable, intent(out) :: error
    type(linear_shell_t) :: m
    real(wp) :: u(nDofNode, nNodes), du(nDofNode, nNodes), f(nDofNode, nNodes), e
    real(wp), allocatable :: sv(:)

    call make_mat(m, error)
    if (allocated(error)) return
    call new_state(m, sv)
    u = 0.0_wp
    du = 0.0_wp
    du(4:6, 1) = [0.0_wp, -0.61474_wp, 1.524_wp]
    du(7:9, 1) = [0.3_wp, 0.2_wp, -1.1_wp]
    du(4:9, 2:) = 1.0_wp
    call element(quad(warped=.false.), u, du, m, sv, 0, f, e, error)
    if (allocated(error)) return
    call check(error, maxval(abs(sv)), 0.0_wp, "the state changes at kinc = 0")
    if (allocated(error)) return
    call check(error, maxval(abs(f)), 0.0_wp, "forces at kinc = 0")
  end subroutine

  subroutine test_element_rigid_two_axes(error)
    !! The test of section 18.8: a rigid rotation about E1, then about E2, with the
    !! matching motion of the nodes, x_I = Q2 Q1 X_I. Strains and forces stay zero.
    !! It checks the update, the directors and the strains together, across an
    !! increment that re-orthonormalizes. With an update from the right, the second
    !! rotation would give transverse shear.
    type(error_type), allocatable, intent(out) :: error
    integer, parameter :: N_INC = 20, KINC_START = 990
    real(wp), parameter :: ANGLE = 0.05_wp
    type(linear_shell_t) :: m
    real(wp) :: x_ref(nDimSpace, nNodes), u(nDofNode, nNodes), du(nDofNode, nNodes), f(nDofNode, nNodes)
    real(wp) :: q(nDimSpace, nDimSpace), dphi(nDimSpace), e
    real(wp), allocatable :: sv(:)
    integer :: inc, node, shape_kind

    call make_mat(m, error)
    if (allocated(error)) return
    do shape_kind = 1, 2
      x_ref = quad(warped=shape_kind == 2)
      call new_state(m, sv)
      q = identity()
      do inc = 1, 2*N_INC
        dphi = 0.0_wp
        dphi(merge(1, 2, inc <= N_INC)) = ANGLE
        q = matmul(rotation(dphi), q)
        u = 0.0_wp
        do node = 1, nNodes
          u(1:3, node) = matmul(q, x_ref(:, node)) - x_ref(:, node)
        end do
        call set_increment(du, dphi)
        call element(x_ref, u, du, m, sv, KINC_START + inc, f, e, error)
        if (allocated(error)) return
        call check(error, max_strain(m, sv) < TOL_STRAIN/QUAD_SIZE, .true., "rigid rotation gives strains")
        if (allocated(error)) return
        call check(error, maxval(abs(f)) < TOL_STRAIN*m%c0(1, 1), .true., "rigid rotation gives forces")
        if (allocated(error)) return
      end do
    end do
  end subroutine

  subroutine test_element_objectivity(error)
    !! A rigid motion on top of a deformation leaves the energy unchanged and only
    !! rotates the forces and moments, also on a warped element.
    type(error_type), allocatable, intent(out) :: error
    type(linear_shell_t) :: m
    real(wp) :: x_ref(nDimSpace, nNodes), u(nDofNode, nNodes), du(nDofNode, nNodes)
    real(wp) :: f(nDofNode, nNodes), f_rigid(nDofNode, nNodes), q(nDimSpace, nDimSpace), e, e_rigid
    real(wp) :: tol
    real(wp), allocatable :: sv(:)
    integer :: node

    call make_mat(m, error)
    if (allocated(error)) return
    x_ref = quad(warped=.true.)
    call deformation(1.0e-3_wp, u, du)
    call new_state(m, sv)
    call element(x_ref, u, du, m, sv, 1, f, e, error)
    if (allocated(error)) return

    call rigid_motion(x_ref, u, du)
    call element(x_ref, u, du, m, sv, 2, f_rigid, e_rigid, error)
    if (allocated(error)) return

    ! Rounding in the positions changes the energy by about force times length
    call check(error, abs(e_rigid - e) < TOL_STRAIN*maxval(abs(f))*QUAD_SIZE, .true., &
               "rigid motion changes the energy")
    if (allocated(error)) return
    q = rotation(RIGID_ROT)
    tol = TOL_STRAIN*m%c0(1, 1)
    do node = 1, nNodes
      call check(error, maxval(abs(f_rigid(1:3, node) - matmul(q, f(1:3, node)))) < tol, .true., &
                 "rigid motion does not just rotate the forces")
      if (allocated(error)) return
      call check(error, maxval(abs(f_rigid(4:6, node) - matmul(q, f(4:6, node)))) < tol, .true., &
                 "rigid motion does not just rotate the moments")
      if (allocated(error)) return
      call check(error, maxval(abs(f_rigid(7:9, node) - matmul(q, f(7:9, node)))) < tol, .true., &
                 "rigid motion does not just rotate the moments of the soft director")
      if (allocated(error)) return
    end do
  end subroutine

  subroutine test_element_self_equilibrium(error)
    !! The net force and the net moment about the origin vanish without any
    !! projection, at large deformation and on a warped element.
    type(error_type), allocatable, intent(out) :: error
    type(linear_shell_t) :: m
    real(wp) :: x_ref(nDimSpace, nNodes), u(nDofNode, nNodes), du(nDofNode, nNodes), f(nDofNode, nNodes)
    real(wp) :: net_f(nDimSpace), net_m(nDimSpace), x(nDimSpace), e, tol
    real(wp), allocatable :: sv(:)
    integer :: node, shape_kind

    call make_mat(m, error)
    if (allocated(error)) return
    do shape_kind = 1, 2
      x_ref = quad(warped=shape_kind == 2)
      call deformation(0.3_wp, u, du)
      call new_state(m, sv)
      call element(x_ref, u, du, m, sv, 1, f, e, error)
      if (allocated(error)) return

      net_f = 0.0_wp
      net_m = 0.0_wp
      do node = 1, nNodes
        x = x_ref(:, node) + u(1:3, node)
        net_f = net_f + f(1:3, node)
        net_m = net_m + cross(x, f(1:3, node)) + f(4:6, node) + f(7:9, node)
      end do
      tol = TOL_STRAIN*maxval(abs(f))
      call check(error, maxval(abs(net_f)) < tol, .true., "the net force does not vanish")
      if (allocated(error)) return
      call check(error, maxval(abs(net_m)) < tol, .true., "the net moment does not vanish")
      if (allocated(error)) return
    end do
  end subroutine

  subroutine test_element_drilling_moment(error)
    !! Section 18.5: without the drilling stiffness, an element has no moment about
    !! its own director at a node, since all rotational entries of B_I are of the
    !! form d_I x a.
    type(error_type), allocatable, intent(out) :: error
    type(linear_shell_t) :: m
    real(wp) :: x_ref(nDimSpace, nNodes), u(nDofNode, nNodes), du(nDofNode, nNodes), f(nDofNode, nNodes)
    real(wp) :: f_drill(nDofNode, nNodes), e_drill
    real(wp) :: normal(nDimSpace), d_node(nDimSpace), q(nDimSpace, nDimSpace), e
    real(wp), allocatable :: sv(:)
    integer :: node, k

    call make_mat(m, error)
    if (allocated(error)) return
    x_ref = quad(warped=.false.)
    q = rotation(ORIENT)
    normal = q(:, 3)
    call deformation(0.1_wp, u, du)
    call new_state(m, sv)
    call element(x_ref, u, du, m, sv, 1, f, e, error)
    if (allocated(error)) return
    call drilling_of_the_note(m, x_ref, u, du, f_drill, e_drill)
    do node = 1, nNodes
      do k = 1, nDir
        d_node = matmul(rotation(du(iRot(k):iRot(k)+2, node)), normal)
        call check(error, abs(dot_product(f(iRot(k):iRot(k)+2, node) - f_drill(iRot(k):iRot(k)+2, node), d_node)) &
                          < TOL_EXACT*maxval(abs(f(4:9, :))), .true., "moment about the director")
        if (allocated(error)) return
      end do
    end do
  end subroutine

  subroutine test_element_drilling_angle(error)
    !! Section 18.9: nodes rotated by -theta about the normal, so the midsurface is
    !! rotated by theta against them, with no strains. Then E = 2 4 (1/2 k theta**2) for
    !! the two directors and m_I = -k theta d_I on each, also beyond pi/2, where sin(theta)
    !! would turn back.
    type(error_type), allocatable, intent(out) :: error
    real(wp), parameter :: ANGLES(4) = [0.3_wp, 1.5_wp, 2.5_wp, -2.5_wp]
    type(linear_shell_t) :: m
    real(wp) :: x_ref(nDimSpace, nNodes), u(nDofNode, nNodes), du(nDofNode, nNodes), f(nDofNode, nNodes)
    real(wp) :: normal(nDimSpace), q(nDimSpace, nDimSpace), e, k, moment
    real(wp), allocatable :: sv(:)
    integer :: angle, node, dir

    call make_mat(m, error)
    if (allocated(error)) return
    x_ref = quad(warped=.false.)
    q = rotation(ORIENT)
    normal = q(:, 3)
    k = DRILL_SCALE*m%gref*m%t*quad_area_of_xloc()/4.0_wp
    u = 0.0_wp
    do angle = 1, size(ANGLES)
      call set_increment(du, -ANGLES(angle)*normal)
      call new_state(m, sv)
      call element(x_ref, u, du, m, sv, 1, f, e, error)
      if (allocated(error)) return
      call check(error, max_strain(m, sv) < TOL_STRAIN/QUAD_SIZE, .true., "rotation about the normal gives strains")
      if (allocated(error)) return
      call check(error, abs(e - 4.0_wp*k*ANGLES(angle)**2) < TOL_STRAIN*k*ANGLES(angle)**2, .true., &
                 "the drilling energy is not 1/2 k theta**2")
      if (allocated(error)) return
      moment = -k*ANGLES(angle)
      do node = 1, nNodes
        do dir = 1, nDir
          call check(error, maxval(abs(f(iRot(dir):iRot(dir)+2, node) - moment*normal)) < TOL_STRAIN*abs(moment), .true., &
                     "the moment is not -k theta d")
          if (allocated(error)) return
        end do
      end do
    end do
  end subroutine

  subroutine test_element_drilling_stretch(error)
    !! Section 18.9: a symmetric in-plane displacement gradient has no drilling
    !! angle, while a rotated one has. The membrane forces have no moment, so all
    !! moments come from the drilling stiffness.
    type(error_type), allocatable, intent(out) :: error
    real(wp), parameter :: GRAD(2, 2) = reshape([0.05_wp, 0.02_wp, 0.02_wp, -0.03_wp], [2, 2])
    type(linear_shell_t) :: m
    real(wp) :: x_ref(nDimSpace, nNodes), u(nDofNode, nNodes), du(nDofNode, nNodes), f(nDofNode, nNodes)
    real(wp) :: q(nDimSpace, nDimSpace), g(2, 2), e, tol
    real(wp), allocatable :: sv(:)
    integer :: node, variant

    call make_mat(m, error, 1) ! symmetric: a membrane strain gives no bending moment
    if (allocated(error)) return
    x_ref = quad(warped=.false.)
    q = rotation(ORIENT)
    tol = TOL_STRAIN*DRILL_SCALE*m%gref*m%t*quad_area_of_xloc()/4.0_wp
    du = 0.0_wp
    do variant = 1, 2
      g = GRAD
      if (variant == 2) g(2, 1) = g(2, 1) + 0.04_wp
      u = 0.0_wp
      do node = 1, nNodes
        u(1:3, node) = matmul(q(:, 1:2), matmul(g, XLOC(:, node)))
      end do
      call new_state(m, sv)
      call element(x_ref, u, du, m, sv, 1, f, e, error)
      if (allocated(error)) return
      call check(error, maxval(abs(f(4:9, :))) < tol, variant == 1, &
                 merge("a symmetric gradient gives a moment ", "a rotated gradient gives no moment  ", variant == 1))
      if (allocated(error)) return
    end do
  end subroutine

  subroutine test_element_energy_gradient(error)
    !! Forces are the gradient of the energy in the displacements, and moments its
    !! gradient in the spatial virtual rotation of (18.4). The rotations are
    !! perturbed through du, so the perturbation is the update the element applies.
    !! On a warped element, with and without a large rigid rotation.
    type(error_type), allocatable, intent(out) :: error
    type(linear_shell_t) :: m
    real(wp) :: x_ref(nDimSpace, nNodes), u(nDofNode, nNodes), du(nDofNode, nNodes)
    real(wp), allocatable :: sv(:)
    integer :: state

    call make_mat(m, error)
    if (allocated(error)) return
    x_ref = quad(warped=.true.)
    call deformation(1.0e-3_wp, u, du)
    call new_state(m, sv)
    do state = 1, 2
      if (state == 2) call rigid_motion(x_ref, u, du)
      call check_gradient(x_ref, u, du, m, sv, error)
      if (allocated(error)) return
    end do
  end subroutine

  subroutine check_gradient(x_ref, u, du, m, sv, error)
    !! Applies du to sv, then compares the element with central differences.
    real(wp), intent(in) :: x_ref(nDimSpace, nNodes), u(nDofNode, nNodes), du(nDofNode, nNodes)
    type(linear_shell_t), intent(in) :: m
    real(wp), intent(inout) :: sv(:)
    type(error_type), allocatable, intent(out) :: error
    real(wp) :: f(nDofNode, nNodes), g(nDofNode, nNodes), f_unused(nDofNode, nNodes)
    real(wp) :: u_step(nDofNode, nNodes), du_step(nDofNode, nNodes), e, e_plus, e_minus, s
    real(wp), allocatable :: sv_step(:)
    integer :: i, node

    call element(x_ref, u, du, m, sv, 1, f, e, error)
    if (allocated(error)) return
    do node = 1, nNodes
      do i = 1, nDofNode
        ! A translation by +-s in u; a rotation by +-s from the left through du
        s = merge(STEP_FD*QUAD_SIZE, STEP_FD, i <= 3)
        u_step = u
        du_step = 0.0_wp
        if (i <= 3) u_step(i, node) = u(i, node) + s
        if (i > 3) du_step(i, node) = s
        sv_step = sv
        call element(x_ref, u_step, du_step, m, sv_step, 1, f_unused, e_plus, error)
        if (allocated(error)) return
        if (i <= 3) u_step(i, node) = u(i, node) - s
        if (i > 3) du_step(i, node) = -s
        sv_step = sv
        call element(x_ref, u_step, du_step, m, sv_step, 1, f_unused, e_minus, error)
        if (allocated(error)) return
        g(i, node) = (e_plus - e_minus)/(2.0_wp*s)
      end do
    end do
    call check(error, maxval(abs(f(1:3, :) - g(1:3, :))) < TOL_FD*maxval(abs(g(1:3, :))), .true., &
               "forces are not the gradient of the energy")
    if (allocated(error)) return
    call check(error, maxval(abs(f(4:9, :) - g(4:9, :))) < TOL_FD*maxval(abs(g(4:9, :))), .true., &
               "moments are not the gradient of the energy")
  end subroutine

  subroutine test_element_against_the_note(error)
    !! Strains and forces against a literal transcription of the note on a flat
    !! element, element_of_the_note, with the two directors (18.1) and the drilling
    !! stiffness (18.15)-(18.19), for the sections of slot 1 and 3. The resultants come from
    !! the state, so this tests the element and not the material.
    type(error_type), allocatable, intent(out) :: error
    real(wp), parameter :: AMPLITUDES(3) = [1.0e-4_wp, 1.0e-2_wp, 0.3_wp]
    type(linear_shell_t) :: m
    real(wp) :: x_ref(nDimSpace, nNodes), u(nDofNode, nNodes), du(nDofNode, nNodes), f(nDofNode, nNodes)
    real(wp) :: x_cur(nDimSpace, nNodes), d_node(nDimSpace, nNodes, nDir), normal(nDimSpace), q(nDimSpace, nDimSpace), e
    real(wp) :: eps(nEps, nIP), sig(nEps, nIP), f_note(nDofNode, nNodes), f_drill(nDofNode, nNodes), e_drill
    real(wp), allocatable :: sv(:)
    integer :: amp, ip, node, k0, k, slot

    x_ref = quad(warped=.false.)
    q = rotation(ORIENT)
    normal = q(:, 3)

    do slot = 1, 3, 2
    call make_mat(m, error, slot)
    if (allocated(error)) return
    do amp = 1, size(AMPLITUDES)
      call deformation(AMPLITUDES(amp), u, du)
      call new_state(m, sv)
      call element(x_ref, u, du, m, sv, 1, f, e, error)
      if (allocated(error)) return
      do node = 1, nNodes
        x_cur(:, node) = x_ref(:, node) + u(1:3, node)
        do k = 1, nDir
          d_node(:, node, k) = matmul(rotation(du(iRot(k):iRot(k)+2, node)), normal)
        end do
      end do
      do ip = 1, nIP
        k0 = (ip-1)*nsv_per_ip(m)
        sig(:, ip) = sv(k0+nEps+1:k0+2*nEps)
      end do

      call element_of_the_note(x_cur, d_node, sig, eps, f_note)
      do ip = 1, nIP
        k0 = (ip-1)*nsv_per_ip(m)
        call check(error, maxval(abs(sv(k0+1:k0+nEps) - eps(:, ip))) < TOL_EXACT/QUAD_SIZE, .true., &
                   "strains differ from (17.11)")
        if (allocated(error)) return
      end do
      call drilling_of_the_note(m, x_ref, u, du, f_drill, e_drill)
      f_note = f_note + f_drill
      call check(error, maxval(abs(f - f_note)) < TOL_EXACT*maxval(abs(f)), .true., &
                 "forces differ from (18.7), (18.8), (18.19)")
      if (allocated(error)) return
    end do
    end do
  end subroutine

  subroutine test_element_beta_against_the_note(error)
    !! The part of the forces that beta adds, against B_I^T (18.7), (18.23) with
    !! the viscous resultants (18.24), from literal strains (17.11) at both ends of a
    !! finite increment.
    type(error_type), allocatable, intent(out) :: error
    type(linear_shell_t) :: m
    real(wp) :: x_ref(nDimSpace, nNodes), u(nDofNode, nNodes), du(nDofNode, nNodes), step(nDofNode, nNodes)
    real(wp) :: f0(nDofNode, nNodes), f(nDofNode, nNodes), f_note(nDofNode, nNodes), f_unused(nDofNode, nNodes), e
    real(wp) :: x_cur(nDimSpace, nNodes), d_node(nDimSpace, nNodes, nDir), normal(nDimSpace), q(nDimSpace, nDimSpace)
    real(wp) :: eps_old(nEps, nIP), eps(nEps, nIP), sig(nEps, nIP)
    real(wp), allocatable :: sv_old(:), sv(:)
    integer :: ip, node, k

    call make_mat(m, error)
    if (allocated(error)) return
    x_ref = quad(warped=.false.)
    q = rotation(ORIENT)
    normal = q(:, 3)

    call deformation(0.1_wp, u, du)
    call new_state(m, sv_old)
    call element(x_ref, u, du, m, sv_old, 1, f_unused, e, error)
    if (allocated(error)) return
    do node = 1, nNodes
      x_cur(:, node) = x_ref(:, node) + u(1:3, node)
      do k = 1, nDir
        d_node(:, node, k) = matmul(rotation(du(iRot(k):iRot(k)+2, node)), normal)
      end do
    end do
    sig = 0.0_wp
    call element_of_the_note(x_cur, d_node, sig, eps_old, f_unused)

    ! An increment unlike the deformation above, with its rotations from the left
    call deformation(0.01_wp, step, du)
    du = step(nDofNode:1:-1, nNodes:1:-1)
    u = u + du
    do node = 1, nNodes
      x_cur(:, node) = x_ref(:, node) + u(1:3, node)
      do k = 1, nDir
        d_node(:, node, k) = matmul(rotation(du(iRot(k):iRot(k)+2, node)), d_node(:, node, k))
      end do
    end do
    call element_of_the_note(x_cur, d_node, sig, eps, f_unused)
    do ip = 1, nIP
      sig(:, ip) = BETA_TEST/DTIME_TEST*matmul(m%c0, eps(:, ip) - eps_old(:, ip))
    end do
    call element_of_the_note(x_cur, d_node, sig, eps, f_note)

    sv = sv_old
    call element_damped(x_ref, u, du, m, sv, 2, 0.0_wp, DTIME_TEST, f0, e, error)
    if (allocated(error)) return
    sv = sv_old
    call element_damped(x_ref, u, du, m, sv, 2, BETA_TEST, DTIME_TEST, f, e, error)
    if (allocated(error)) return
    call check(error, maxval(abs(f_note)) > 0.0_wp, .true., "the increment gives no damping forces")
    if (allocated(error)) return
    ! Differences of larger forces, so the bound is relative to those
    call check(error, maxval(abs(f - f0 - f_note)) < TOL_STRAIN*maxval(abs(f)), .true., &
               "the damping forces differ from the note")
  end subroutine

  subroutine test_element_beta_rigid_motion(error)
    !! A rigid motion of any size over the increment adds no damping forces. This
    !! is why the rate is a strain difference: B q_dot with the velocities half a
    !! step behind the configuration leaves (dtime/2)|v,a|**2.
    type(error_type), allocatable, intent(out) :: error
    type(linear_shell_t) :: m
    real(wp) :: x_ref(nDimSpace, nNodes), u(nDofNode, nNodes), du(nDofNode, nNodes)
    real(wp) :: f0(nDofNode, nNodes), f(nDofNode, nNodes), e
    real(wp), allocatable :: sv_old(:), sv(:)

    call make_mat(m, error)
    if (allocated(error)) return
    x_ref = quad(warped=.true.)
    call deformation(1.0e-3_wp, u, du)
    call new_state(m, sv_old)
    call element(x_ref, u, du, m, sv_old, 1, f, e, error)
    if (allocated(error)) return

    call rigid_motion(x_ref, u, du)
    sv = sv_old
    call element_damped(x_ref, u, du, m, sv, 2, 0.0_wp, DTIME_TEST, f0, e, error)
    if (allocated(error)) return
    sv = sv_old
    call element_damped(x_ref, u, du, m, sv, 2, BETA_TEST, DTIME_TEST, f, e, error)
    if (allocated(error)) return
    call check(error, maxval(abs(f - f0)) < TOL_STRAIN*BETA_TEST/DTIME_TEST*m%c0(1, 1), .true., &
               "a rigid motion gives damping forces")
  end subroutine

  subroutine test_element_beta_self_equilibrium(error)
    !! The damping forces have no net force or moment, on a warped element at a
    !! large deformation, since they are B_I^T of some resultants.
    type(error_type), allocatable, intent(out) :: error
    type(linear_shell_t) :: m
    real(wp) :: x_ref(nDimSpace, nNodes), u(nDofNode, nNodes), du(nDofNode, nNodes), f(nDofNode, nNodes)
    real(wp) :: net_f(nDimSpace), net_m(nDimSpace), x(nDimSpace), e, tol
    real(wp), allocatable :: sv(:)
    integer :: node

    call make_mat(m, error)
    if (allocated(error)) return
    x_ref = quad(warped=.true.)
    call deformation(0.3_wp, u, du)
    call new_state(m, sv)
    call element_damped(x_ref, u, du, m, sv, 1, BETA_TEST, DTIME_TEST, f, e, error)
    if (allocated(error)) return

    net_f = 0.0_wp
    net_m = 0.0_wp
    do node = 1, nNodes
      x = x_ref(:, node) + u(1:3, node)
      net_f = net_f + f(1:3, node)
      net_m = net_m + cross(x, f(1:3, node)) + f(4:6, node) + f(7:9, node)
    end do
    tol = TOL_STRAIN*maxval(abs(f))
    call check(error, maxval(abs(net_f)) < tol, .true., "the net force does not vanish")
    if (allocated(error)) return
    call check(error, maxval(abs(net_m)) < tol, .true., "the net moment does not vanish")
  end subroutine

  subroutine test_element_beta_dissipates(error)
    !! The damping forces do positive work on a small deforming increment, and their
    !! work doubles with beta.
    type(error_type), allocatable, intent(out) :: error
    type(linear_shell_t) :: m
    real(wp) :: x_ref(nDimSpace, nNodes), u(nDofNode, nNodes), du(nDofNode, nNodes)
    real(wp) :: f0(nDofNode, nNodes), f(nDofNode, nNodes), e, work_1, work_2
    real(wp), allocatable :: sv_old(:), sv(:)

    call make_mat(m, error)
    if (allocated(error)) return
    x_ref = quad(warped=.true.)
    call deformation(1.0e-3_wp, u, du)
    call new_state(m, sv_old)
    sv = sv_old
    call element_damped(x_ref, u, du, m, sv, 1, 0.0_wp, DTIME_TEST, f0, e, error)
    if (allocated(error)) return
    sv = sv_old
    call element_damped(x_ref, u, du, m, sv, 1, BETA_TEST, DTIME_TEST, f, e, error)
    if (allocated(error)) return
    work_1 = sum(du*(f - f0))
    sv = sv_old
    call element_damped(x_ref, u, du, m, sv, 1, 2.0_wp*BETA_TEST, DTIME_TEST, f, e, error)
    if (allocated(error)) return
    work_2 = sum(du*(f - f0))

    call check(error, work_1 > 0.0_wp, .true., "the damping forces do negative work")
    if (allocated(error)) return
    call check(error, abs(work_2/work_1 - 2.0_wp) < 1.0e-2_wp, .true., "the damping forces are not linear in beta")
  end subroutine

  subroutine test_element_beta_forces_only(error)
    !! The damping enters neither the energy nor the stored strains and resultants.
    type(error_type), allocatable, intent(out) :: error
    type(linear_shell_t) :: m
    real(wp) :: x_ref(nDimSpace, nNodes), u(nDofNode, nNodes), du(nDofNode, nNodes)
    real(wp) :: f0(nDofNode, nNodes), f(nDofNode, nNodes), e0, e
    real(wp), allocatable :: sv0(:), sv(:)

    call make_mat(m, error)
    if (allocated(error)) return
    x_ref = quad(warped=.true.)
    call deformation(1.0e-2_wp, u, du)
    call new_state(m, sv0)
    call new_state(m, sv)
    call element_damped(x_ref, u, du, m, sv0, 1, 0.0_wp, DTIME_TEST, f0, e0, error)
    if (allocated(error)) return
    call element_damped(x_ref, u, du, m, sv, 1, BETA_TEST, DTIME_TEST, f, e, error)
    if (allocated(error)) return
    call check(error, any(f /= f0), .true., "beta changes nothing")
    if (allocated(error)) return
    call check(error, e == e0, .true., "beta changes the energy")
    if (allocated(error)) return
    call check(error, all(sv == sv0), .true., "beta changes the stored state")
  end subroutine

  subroutine test_element_beta_zero_dtime(error)
    !! The zero time increment of Abaqus's call at kinc = 0 has no rate.
    type(error_type), allocatable, intent(out) :: error
    type(linear_shell_t) :: m
    real(wp) :: x_ref(nDimSpace, nNodes), u(nDofNode, nNodes), du(nDofNode, nNodes)
    real(wp) :: f0(nDofNode, nNodes), f(nDofNode, nNodes), e
    real(wp), allocatable :: sv(:)

    call make_mat(m, error)
    if (allocated(error)) return
    x_ref = quad(warped=.true.)
    call deformation(1.0e-2_wp, u, du)
    call new_state(m, sv)
    call element_damped(x_ref, u, du, m, sv, 1, 0.0_wp, 0.0_wp, f0, e, error)
    if (allocated(error)) return
    call new_state(m, sv)
    call element_damped(x_ref, u, du, m, sv, 1, BETA_TEST, 0.0_wp, f, e, error)
    if (allocated(error)) return
    call check(error, all(f == f0), .true., "zero dtime gives damping forces")
  end subroutine

  subroutine test_mass_against_the_note(error)
    !! The masses against (18.10), (18.10a) and the first form of (18.10b), which
    !! needs no area, on a flat and on a warped element.
    type(error_type), allocatable, intent(out) :: error
    real(wp), parameter :: RHO = 2.5_wp, THICK = 0.03_wp
    real(wp), parameter :: ZETA_I(2, nNodes) = reshape([-1.0_wp, -1.0_wp, 1.0_wp, -1.0_wp, &
                                                        1.0_wp, 1.0_wp, -1.0_wp, 1.0_wp], [2, nNodes])
    real(wp), parameter :: FAC(nDir) = [1.7_wp, 1.0_wp]
    real(wp) :: x_ref(nDimSpace, nNodes), g1(nDimSpace), g2(nDimSpace), area, len_char, r, m_trans, m_rot(nDir)
    integer :: shape_kind, k

    do shape_kind = 1, 2
      x_ref = quad(warped=shape_kind == 2)
      g1 = 0.25_wp*matmul(x_ref, ZETA_I(1, :))
      g2 = 0.25_wp*matmul(x_ref, ZETA_I(2, :))
      len_char = 2.0_wp*norm2(cross(g1, g2))/max(norm2(g1), norm2(g2))
      area = quad_area(x_ref)
      ! The rotary inertia per area of a director is FAC rho t**3/12, a section as thick as FAC t
      call lumped_nodal_mass(RHO, THICK, FAC*RHO*THICK**3/12.0_wp, x_ref, area, m_trans, m_rot)
      call check(error, abs(m_trans - RHO*THICK*area/4.0_wp) <= TOL_EXACT*m_trans, .true., "m_trans is not (18.10)")
      if (allocated(error)) return
      do k = 1, nDir
        r = (16.0_wp + 0.25_wp**4*(3.0_wp*len_char**2/(FAC(k)*THICK**2))**4)**0.25_wp
        call check(error, abs(m_rot(k) - r*FAC(k)*RHO*THICK**3/12.0_wp*area/4.0_wp) <= TOL_EXACT*m_rot(k), .true., &
                   "m_rot is not (18.10)")
        if (allocated(error)) return
      end do
    end do
  end subroutine

  subroutine test_mass_characteristic_length(error)
    !! L of (18.10b): the edge of a square, the short edge of a rectangle, and the
    !! area over the long side of a parallelogram, in the plane and rotated.
    type(error_type), allocatable, intent(out) :: error
    real(wp), parameter :: THICK = 0.03_wp
    real(wp), parameter :: SHAPES(2, nNodes, 3) = reshape([ &
      0.0_wp, 0.0_wp, 0.7_wp, 0.0_wp, 0.7_wp, 0.7_wp, 0.0_wp, 0.7_wp, &
      0.0_wp, 0.0_wp, 3.0_wp, 0.0_wp, 3.0_wp, 0.5_wp, 0.0_wp, 0.5_wp, &
      0.0_wp, 0.0_wp, 2.0_wp, 0.0_wp, 5.0_wp, 1.0_wp, 3.0_wp, 1.0_wp], [2, nNodes, 3])
    real(wp) :: len_char(3), x_ref(nDimSpace, nNodes), expected
    integer :: k, orient_kind

    ! The parallelogram has the sides 2 and sqrt(10), and the area 2
    len_char = [0.7_wp, 0.5_wp, 2.0_wp/sqrt(10.0_wp)]
    do k = 1, 3
      do orient_kind = 1, 2
        x_ref = placed(SHAPES(:, :, k), orient_kind == 2)
        expected = (16.0_wp + (0.75_wp*(len_char(k)/THICK)**2)**4)**0.25_wp
        call check(error, abs(rotary_scale(THICK, x_ref, quad_area(x_ref)) - expected) <= TOL_STRAIN*expected, .true., &
                   "wrong characteristic length")
        if (allocated(error)) return
      end do
    end do
  end subroutine

  subroutine test_mass_scale_limits(error)
    !! R of (18.10a) approaches 3 eps L**2/t**2 for a thin shell and 2 for a thick
    !! one, and stays above 2. Here L = 1.
    type(error_type), allocatable, intent(out) :: error
    real(wp), parameter :: SQUARE(2, nNodes) = reshape([0.0_wp, 0.0_wp, 1.0_wp, 0.0_wp, &
                                                        1.0_wp, 1.0_wp, 0.0_wp, 1.0_wp], [2, nNodes])
    real(wp) :: x_ref(nDimSpace, nNodes), area, r

    x_ref = placed(SQUARE, .false.)
    area = quad_area(x_ref)
    r = rotary_scale(1.0e-3_wp, x_ref, area)
    call check(error, abs(r/0.75e6_wp - 1.0_wp) <= TOL_EXACT, .true., "wrong limit for a thin shell")
    if (allocated(error)) return
    r = rotary_scale(1.0e3_wp, x_ref, area)
    call check(error, abs(r - 2.0_wp) <= TOL_EXACT, .true., "wrong limit for a thick shell")
    if (allocated(error)) return
    r = rotary_scale(1.0_wp, x_ref, area)
    call check(error, r > 2.0_wp, .true., "R is not above 2")
  end subroutine

  subroutine test_mass_in_the_damping(error)
    !! The mass damping of a rigid velocity field uses the masses of amass.
    type(error_type), allocatable, intent(out) :: error
    type(linear_shell_t) :: m
    real(wp) :: x_ref(nDimSpace, nNodes), u(nDofNode, nNodes), v(nDofNode, nNodes), f(nDofNode, nNodes)
    real(wp) :: m_trans, m_rot(nDir), e, char_len
    real(wp), allocatable :: sv(:)
    type(shell4_work_t) :: work
    logical :: ok
    integer :: k

    call make_mat(m, error)
    if (allocated(error)) return
    x_ref = quad(warped=.false.)
    call new_state(m, sv)
    u = 0.0_wp
    v = spread([1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp, 5.0_wp, 6.0_wp, 7.0_wp, 8.0_wp, 9.0_wp], 2, nNodes)
    call shell4_force(x_ref, u, u, v, m, sv, 1.0e-6_wp, 1, 0.0_wp, f, e, char_len, ok, work)
    call check(error, ok, .true., "the test element is degenerate")
    if (allocated(error)) return
    call lumped_nodal_mass(m%rho, m%t, m%rinertia, x_ref, quad_area(x_ref), m_trans, m_rot)
    call check(error, maxval(abs(f(1:3, :) - DAMP_TRANS*m_trans*v(1:3, :))) <= TOL_STRAIN*DAMP_TRANS*m_trans, .true., &
               "the translational damping does not use m_trans")
    if (allocated(error)) return
    do k = 1, nDir
      call check(error, maxval(abs(f(iRot(k):iRot(k)+2, :) - DAMP_ROT*m_rot(k)*v(iRot(k):iRot(k)+2, :))) &
                        <= TOL_STRAIN*DAMP_ROT*m_rot(k), .true., "the rotational damping does not use m_rot")
      if (allocated(error)) return
    end do
  end subroutine

  subroutine test_stable_time_step(error)
    !! The largest frequency of M**-1 K at the zero state, K by central differences of the
    !! element forces and M the lumped mass, allows a central difference step of 2/omega. The
    !! step CWAVE_SAFETY*L/c of the wrapper stays below it, for the sections of slot 1 and 3.
    type(error_type), allocatable, intent(out) :: error
    type(linear_shell_t) :: m
    real(wp) :: x_ref(nDimSpace, nNodes), u(nDofNode, nNodes), du(nDofNode, nNodes), f(nDofNode, nNodes)
    real(wp) :: kmat(nDofNode*nNodes, nDofNode*nNodes), mdiag(nDofNode*nNodes), mt, mr(nDir)
    real(wp) :: z(nDofNode*nNodes), w(nDofNode*nNodes), lambda, dt_crit, dt_stable, s, e, area
    real(wp), allocatable :: sv(:)
    integer :: slot, i, j, it, node

    x_ref = quad(warped=.false.)
    area = quad_area(x_ref)
    do slot = 1, 3, 2
      call make_mat(m, error, slot)
      if (allocated(error)) return
      do j = 1, nDofNode*nNodes
        node = (j - 1)/nDofNode + 1
        i = j - (node - 1)*nDofNode
        s = merge(STEP_FD*QUAD_SIZE, STEP_FD, i <= 3)
        do it = -1, 1, 2
          u = 0.0_wp
          du = 0.0_wp
          if (i <= 3) u(i, node) = real(it, wp)*s
          if (i > 3) du(i, node) = real(it, wp)*s
          call new_state(m, sv)
          call element(x_ref, u, du, m, sv, 1, f, e, error)
          if (allocated(error)) return
          kmat(:, j) = kmat_column(f, kmat(:, j), it)
        end do
        kmat(:, j) = kmat(:, j)/(2.0_wp*s)
      end do
      call lumped_nodal_mass(m%rho, m%t, m%rinertia, x_ref, area, mt, mr)
      do j = 1, nDofNode*nNodes
        i = j - ((j - 1)/nDofNode)*nDofNode
        mdiag(j) = merge(mt, merge(mr(2), mr(1), i <= 6), i <= 3)
      end do
      ! Power iteration; the rigid modes have no stiffness, so the largest value is the one found
      z = [(1.0_wp + 0.01_wp*real(mod(j*7, 11), wp), j = 1, nDofNode*nNodes)]
      lambda = 0.0_wp
      do it = 1, 3000
        w = matmul(kmat, z)/mdiag
        lambda = sqrt(sum(w*w)/sum(z*z))
        z = w/norm2(w)
      end do
      dt_crit = 2.0_wp/sqrt(lambda)
      dt_stable = CWAVE_SAFETY*sqrt(area)/m%wave_speed()
      call check(error, dt_stable < dt_crit, .true., "the wrapper's time step is above the stability limit")
      if (allocated(error)) return
    end do
  end subroutine

  pure function kmat_column(f, old, it) result(col)
    !! Accumulates the central difference of the forces: -f at it = -1, then +f at it = 1.
    real(wp), intent(in) :: f(nDofNode, nNodes), old(nDofNode*nNodes)
    integer, intent(in) :: it
    real(wp) :: col(nDofNode*nNodes)

    col = merge(0.0_wp, old, it < 0) + real(it, wp)*reshape(f, [nDofNode*nNodes])
  end function

  ! --- helpers -------------------------------------------------------------

  function placed(x_plane, rotated) result(x_ref)
    !! A flat quad from its coordinates in the plane, optionally in the orientation
    !! and at the offset of the test element.
    real(wp), intent(in) :: x_plane(2, nNodes)
    logical, intent(in) :: rotated
    real(wp) :: x_ref(nDimSpace, nNodes)
    integer :: node

    x_ref(1:2, :) = x_plane
    x_ref(3, :) = 0.0_wp
    if (rotated) then
      x_ref = matmul(rotation(ORIENT), x_ref)
      do node = 1, nNodes
        x_ref(:, node) = x_ref(:, node) + OFFSET
      end do
    end if
  end function

  subroutine element_of_the_note(x_cur, d_node, sig, eps, f_note)
    !! A literal transcription of the note, with dense matrices, on the flat test
    !! element: the interpolation (18.2) and (18.3), the strains (17.11), the matrix
    !! B_I (18.7), and the sum (18.8) with rows 1:9 at the 2x2 points and rows 10:13 at
    !! the centre, for the resultants sig at each point. The strains are the membrane strains,
    !! the curvatures of the soft and the hard director, and their shears.
    real(wp), intent(in) :: x_cur(nDimSpace, nNodes), d_node(nDimSpace, nNodes, nDir), sig(nEps, nIP)
    real(wp), intent(out) :: eps(nEps, nIP), f_note(nDofNode, nNodes)
    real(wp), parameter :: GP = 1.0_wp/sqrt(3.0_wp)
    real(wp), parameter :: ZETA(2, nIP) = reshape([-GP, -GP, -GP, GP, GP, -GP, GP, GP, 0.0_wp, 0.0_wp], [2, nIP])
    real(wp), parameter :: ZETA_I(2, nNodes) = reshape([-1.0_wp, -1.0_wp, 1.0_wp, -1.0_wp, &
                                                        1.0_wp, 1.0_wp, -1.0_wp, 1.0_wp], [2, nNodes])
    real(wp) :: shape_fn(nNodes), d_zeta(nNodes, 2), d_x(nNodes, 2), jac(2, 2), det, w
    real(wp) :: x1(nDimSpace), x2(nDimSpace), d0(nDimSpace, nDir), d1(nDimSpace, nDir), d2(nDimSpace, nDir)
    real(wp) :: b(nEps, nDofNode)
    integer :: ip, node, k

    f_note = 0.0_wp
    do ip = 1, nIP
      shape_fn = 0.25_wp*(1.0_wp + ZETA(1, ip)*ZETA_I(1, :))*(1.0_wp + ZETA(2, ip)*ZETA_I(2, :))
      d_zeta(:, 1) = 0.25_wp*ZETA_I(1, :)*(1.0_wp + ZETA(2, ip)*ZETA_I(2, :))
      d_zeta(:, 2) = 0.25_wp*ZETA_I(2, :)*(1.0_wp + ZETA(1, ip)*ZETA_I(1, :))
      ! (16.16), (17.12)
      jac = matmul(XLOC, d_zeta)
      det = jac(1, 1)*jac(2, 2) - jac(1, 2)*jac(2, 1)
      d_x = matmul(d_zeta, reshape([jac(2, 2), -jac(2, 1), -jac(1, 2), jac(1, 1)], [2, 2]))/det

      x1 = matmul(x_cur, d_x(:, 1))
      x2 = matmul(x_cur, d_x(:, 2))
      do k = 1, nDir
        d0(:, k) = matmul(d_node(:, :, k), shape_fn)
        d1(:, k) = matmul(d_node(:, :, k), d_x(:, 1))
        d2(:, k) = matmul(d_node(:, :, k), d_x(:, 2))
      end do

      ! (17.11), the director k = 1 soft and 2 hard
      eps(:, ip) = [0.5_wp*(dot_product(x1, x1) - 1.0_wp), 0.5_wp*(dot_product(x2, x2) - 1.0_wp), dot_product(x1, x2), &
                    dot_product(x1, d1(:, 1)), dot_product(x2, d2(:, 1)), dot_product(x1, d2(:, 1)) + dot_product(x2, d1(:, 1)), &
                    dot_product(x1, d1(:, 2)), dot_product(x2, d2(:, 2)), dot_product(x1, d2(:, 2)) + dot_product(x2, d1(:, 2)), &
                    dot_product(x1, d0(:, 1)), dot_product(x2, d0(:, 1)), dot_product(x1, d0(:, 2)), dot_product(x2, d0(:, 2))]

      w = merge(det, 4.0_wp*det, ip < nIP)
      do node = 1, nNodes
        ! (18.7), row by row
        b = 0.0_wp
        b(1, 1:3) = d_x(node, 1)*x1
        b(2, 1:3) = d_x(node, 2)*x2
        b(3, 1:3) = d_x(node, 1)*x2 + d_x(node, 2)*x1
        do k = 1, nDir
          b(3*k+1, 1:3) = d_x(node, 1)*d1(:, k)
          b(3*k+2, 1:3) = d_x(node, 2)*d2(:, k)
          b(3*k+3, 1:3) = d_x(node, 1)*d2(:, k) + d_x(node, 2)*d1(:, k)
          b(8+2*k, 1:3) = d_x(node, 1)*d0(:, k)
          b(9+2*k, 1:3) = d_x(node, 2)*d0(:, k)
          b(3*k+1, iRot(k):iRot(k)+2) = d_x(node, 1)*cross(d_node(:, node, k), x1)
          b(3*k+2, iRot(k):iRot(k)+2) = d_x(node, 2)*cross(d_node(:, node, k), x2)
          b(3*k+3, iRot(k):iRot(k)+2) = d_x(node, 1)*cross(d_node(:, node, k), x2) &
                                      + d_x(node, 2)*cross(d_node(:, node, k), x1)
          b(8+2*k, iRot(k):iRot(k)+2) = shape_fn(node)*cross(d_node(:, node, k), x1)
          b(9+2*k, iRot(k):iRot(k)+2) = shape_fn(node)*cross(d_node(:, node, k), x2)
        end do
        if (ip < nIP) then
          f_note(:, node) = f_note(:, node) + w*matmul(transpose(b(1:9, :)), sig(1:9, ip))
        else
          f_note(:, node) = f_note(:, node) + w*matmul(transpose(b(10:13, :)), sig(10:13, ip))
        end if
      end do
    end do
  end subroutine

  subroutine drilling_of_the_note(m, x_ref, u, du, f_drill, e_drill)
    !! A literal transcription of (18.15)-(18.19), with rotations applied to the
    !! zero state, on a flat element in its orientation. The polar decomposition
    !! itself is not used: S, C and atan2 are (18.16).
    type(linear_shell_t), intent(in) :: m
    real(wp), intent(in) :: x_ref(nDimSpace, nNodes), u(nDofNode, nNodes), du(nDofNode, nNodes)
    real(wp), intent(out) :: f_drill(nDofNode, nNodes), e_drill
    real(wp), parameter :: ZETA_I(2, nNodes) = reshape([-1.0_wp, -1.0_wp, 1.0_wp, -1.0_wp, &
                                                        1.0_wp, 1.0_wp, -1.0_wp, 1.0_wp], [2, nNodes])
    real(wp) :: q(nDimSpace, nDimSpace), r(nDimSpace, nDimSpace), t1(nDimSpace), t2(nDimSpace)
    real(wp) :: x1(nDimSpace), x2(nDimSpace), c1(nDimSpace), c2(nDimSpace), x_cur(nDimSpace, nNodes)
    real(wp) :: d_zeta(nNodes, 2), d_x(nNodes, 2), jac(2, 2), det, s, c, theta, k, g
    integer :: i, j, kd

    q = rotation(ORIENT)
    x_cur = x_ref + u(1:3, :)
    d_zeta(:, 1) = 0.25_wp*ZETA_I(1, :)
    d_zeta(:, 2) = 0.25_wp*ZETA_I(2, :)
    jac = matmul(XLOC, d_zeta)
    det = jac(1, 1)*jac(2, 2) - jac(1, 2)*jac(2, 1)
    d_x = matmul(d_zeta, reshape([jac(2, 2), -jac(2, 1), -jac(1, 2), jac(1, 1)], [2, 2]))/det
    x1 = matmul(x_cur, d_x(:, 1))
    x2 = matmul(x_cur, d_x(:, 2))
    k = DRILL_SCALE*m%gref*m%t*det

    f_drill = 0.0_wp
    e_drill = 0.0_wp
    do kd = 1, nDir
    do i = 1, nNodes
      r = rotation(du(iRot(kd):iRot(kd)+2, i))
      t1 = matmul(r, q(:, 1))
      t2 = matmul(r, q(:, 2))
      s = dot_product(t2, x1) - dot_product(t1, x2)
      c = dot_product(t1, x1) + dot_product(t2, x2)
      theta = atan2(s, c)
      e_drill = e_drill + 0.5_wp*k*theta**2
      g = k*theta/(s**2 + c**2)
      c1 = c*t2 - s*t1
      c2 = -c*t1 - s*t2
      do j = 1, nNodes
        f_drill(1:3, j) = f_drill(1:3, j) + g*(d_x(j, 1)*c1 + d_x(j, 2)*c2)
      end do
      f_drill(iRot(kd):iRot(kd)+2, i) = f_drill(iRot(kd):iRot(kd)+2, i) + g*(cross(c1, x1) + cross(c2, x2))
    end do
    end do
  end subroutine

  pure real(wp) function quad_area_of_xloc()
    !! Area of the flat test element, from its diagonals.
    quad_area_of_xloc = 0.5_wp*abs((XLOC(1, 3) - XLOC(1, 1))*(XLOC(2, 4) - XLOC(2, 2)) &
                                 - (XLOC(2, 3) - XLOC(2, 1))*(XLOC(1, 4) - XLOC(1, 2)))
  end function

  subroutine make_mat(m, error, slot)
    !! The sandwich section of slot 3, or the one of slot 1
    type(linear_shell_t), intent(out) :: m
    type(error_type), allocatable, intent(out) :: error
    integer, intent(in), optional :: slot
    logical :: ok
    character(len=:), allocatable :: msg
    integer :: s

    s = 3
    if (present(slot)) s = slot
    call m%load(s, ok, msg)
    if (.not. ok) call test_failed(error, msg)
  end subroutine

  subroutine new_state(m, sv)
    !! Zero state: no strains, and R_I = I.
    type(linear_shell_t), intent(in) :: m
    real(wp), allocatable, intent(out) :: sv(:)

    allocate(sv(nsvars_required(m)), source=0.0_wp)
  end subroutine

  subroutine element(x_ref, u, du, m, sv, kinc, f, e, error)
    !! One force call without velocities and without beta, so no damping contributes.
    real(wp), intent(in) :: x_ref(nDimSpace, nNodes), u(nDofNode, nNodes), du(nDofNode, nNodes)
    type(linear_shell_t), intent(in) :: m
    real(wp), intent(inout) :: sv(:)
    integer, intent(in) :: kinc
    real(wp), intent(out) :: f(nDofNode, nNodes), e
    type(error_type), allocatable, intent(out) :: error

    call element_damped(x_ref, u, du, m, sv, kinc, 0.0_wp, 1.0e-6_wp, f, e, error)
  end subroutine

  subroutine element_damped(x_ref, u, du, m, sv, kinc, beta, dtime, f, e, error)
    !! One force call without velocities, so the only damping is that of beta.
    real(wp), intent(in) :: x_ref(nDimSpace, nNodes), u(nDofNode, nNodes), du(nDofNode, nNodes)
    type(linear_shell_t), intent(in) :: m
    real(wp), intent(inout) :: sv(:)
    integer, intent(in) :: kinc
    real(wp), intent(in) :: beta, dtime
    real(wp), intent(out) :: f(nDofNode, nNodes), e
    type(error_type), allocatable, intent(out) :: error
    real(wp) :: v(nDofNode, nNodes), char_len
    type(shell4_work_t) :: work
    logical :: ok

    v = 0.0_wp
    call shell4_force(x_ref, u, du, v, m, sv, dtime, kinc, beta, f, e, char_len, ok, work)
    if (.not. ok) call test_failed(error, "the test element is degenerate")
  end subroutine

  pure function quad(warped) result(x_ref)
    !! The test element in its orientation, flat or with its nodes alternately
    !! moved out of the plane.
    logical, intent(in) :: warped
    real(wp) :: x_ref(nDimSpace, nNodes), q(nDimSpace, nDimSpace), height
    integer :: node

    q = rotation(ORIENT)
    do node = 1, nNodes
      height = merge(0.02_wp*QUAD_SIZE*(-1.0_wp)**node, 0.0_wp, warped)
      x_ref(:, node) = XLOC(1, node)*q(:, 1) + XLOC(2, node)*q(:, 2) + height*q(:, 3) + OFFSET
    end do
  end function

  subroutine deformation(amplitude, u, du)
    !! A fixed irregular deformation. du(4:9) are the rotation vectors of R_I of the two
    !! directors when applied to the zero state; u(4:9) repeats them, and the element ignores it.
    real(wp), intent(in) :: amplitude
    real(wp), intent(out) :: u(nDofNode, nNodes), du(nDofNode, nNodes)
    integer :: seed, node, k

    seed = 4242
    do node = 1, nNodes
      do k = 1, 3
        u(k, node) = 0.2_wp*amplitude*QUAD_SIZE*rnd(seed)
        u(3+k, node) = amplitude*rnd(seed)
        u(6+k, node) = amplitude*rnd(seed)
      end do
    end do
    du = u
  end subroutine

  subroutine rigid_motion(x_ref, u, du)
    !! Superposes the rigid motion: x -> Q x + c on the displacements, and du such
    !! that the update gives R -> Q R.
    real(wp), intent(in) :: x_ref(nDimSpace, nNodes)
    real(wp), intent(inout) :: u(nDofNode, nNodes)
    real(wp), intent(out) :: du(nDofNode, nNodes)
    real(wp) :: q(nDimSpace, nDimSpace)
    integer :: node

    q = rotation(RIGID_ROT)
    do node = 1, nNodes
      u(1:3, node) = matmul(q, x_ref(:, node) + u(1:3, node)) + RIGID_SHIFT - x_ref(:, node)
    end do
    call set_increment(du, RIGID_ROT)
  end subroutine

  pure real(wp) function max_strain(m, sv)
    !! Largest strain of all integration points in the state.
    type(linear_shell_t), intent(in) :: m
    real(wp), intent(in) :: sv(:)
    integer :: ip, k0

    max_strain = 0.0_wp
    do ip = 1, nIP
      k0 = (ip-1)*nsv_per_ip(m)
      max_strain = max(max_strain, maxval(abs(sv(k0+1:k0+nEps))))
    end do
  end function

  pure function cross(a, b) result(c)
    real(wp), intent(in) :: a(nDimSpace), b(nDimSpace)
    real(wp) :: c(nDimSpace)

    c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
  end function

  real(wp) function rnd(s)
    !! Deterministic uniform value in [-1, 1).
    integer, intent(inout) :: s

    s = int(modulo(48271_8*int(s, 8), 2147483647_8))
    rnd = 2.0_wp*real(s, wp)/2147483647.0_wp - 1.0_wp
  end function

  subroutine set_increment(du, dphi)
    real(wp), intent(out) :: du(nDofNode, nNodes)
    real(wp), intent(in) :: dphi(nDimSpace)
    integer :: node

    du = 0.0_wp
    do node = 1, nNodes
      du(4:9, node) = [dphi, dphi]
    end do
  end subroutine

  pure function identity() result(i3)
    real(wp) :: i3(nDimSpace, nDimSpace)
    integer :: i

    i3 = 0.0_wp
    do i = 1, nDimSpace
      i3(i, i) = 1.0_wp
    end do
  end function

  pure function rotation(dphi) result(q)
    !! Rodrigues' formula, in the closed form.
    real(wp), intent(in) :: dphi(nDimSpace)
    real(wp) :: q(nDimSpace, nDimSpace), k(nDimSpace, nDimSpace), t

    k = 0.0_wp
    k(1, 2) = -dphi(3); k(1, 3) =  dphi(2)
    k(2, 1) =  dphi(3); k(2, 3) = -dphi(1)
    k(3, 1) = -dphi(2); k(3, 2) =  dphi(1)
    t = norm2(dphi)
    q = identity() + sin(t)/t*k + 2.0_wp*(sin(0.5_wp*t)/t)**2*matmul(k, k)
  end function

  pure real(wp) function defect(r)
    !! Largest entry of R^T R - I.
    real(wp), intent(in) :: r(nDimSpace, nDimSpace)

    defect = maxval(abs(matmul(transpose(r), r) - identity()))
  end function

end module
