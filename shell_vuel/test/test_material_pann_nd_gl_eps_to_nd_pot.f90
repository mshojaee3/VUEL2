module test_material_pann_nd_gl_eps_to_nd_pot
  !! Unit tests for the PANN shell section law in src/material/pann.fypp.
  !!
  !! The model under test is the one fypp compiles into slot 2 from
  !! fypp_codegen/default_materials.json (-> default_shell_pann/), an
  !! export written by the real exporter. The reference numbers below come
  !! from NumPy reading the same .npy files. If that model changes, update
  !! them too.
  !!
  !! Its config is deliberately edited to `h = 0.05` and `cs = 2.5e4`: the
  !! export's own `h = 1` and `cs = 1` would hide every scaling the law
  !! applies -- a wrong thickness exponent, or the wrong six of the eight
  !! strain components scaled, would all still come out right. The net-only
  !! references (weights, `nn(0)` and its gradient) do not depend on either.
  !!
  !! A malformed model no longer reaches Fortran: materials_codegen.py
  !! rejects it when the sources are generated.
  use testdrive, only: new_unittest, unittest_type, error_type, check, test_failed
  use material_base, only: wp
  use material_pann_nd_gl_eps_to_nd_pot, only: pann_nd_gl_eps_to_nd_pot_shell_t
  use forward_ad, only: dual1_n8, ad_value, assignment(=)
  use material_base, only: nsec, IDX_HARD
  implicit none
  private
  public :: collect_material_pann_nd_gl_eps_to_nd_pot

  integer, parameter :: PANN_SLOT = 2
    !! The PANN slot of fypp_codegen/default_materials.json.
  integer, parameter :: LINEAR_SLOT = 1
    !! A slot that is compiled in, but not as a PANN model.

  ! Reference parameters, read out of the model file itself.
  real(wp), parameter :: RHO_R = 1.0e3_wp
  integer, parameter :: WIDTH_SIZES_R(2) = [128, 128]
  integer, parameter :: N_IN_R = 8, N_OUT_R = 1

  ! NumPy, on layers/0/weight, which is (8,128) there and (128,8) here:
  !     w[0,0] and w[1,0]
  real(wp), parameter :: W11_R = 9.46691756111828035e-03_wp
  real(wp), parameter :: W12_R = -5.73903757924762781e-01_wp

  ! The net alone at zero input: value and gradient. These are what the
  ! normalization subtracts, so they are checked against NumPy before
  ! anything that depends on them.
  real(wp), parameter :: NN_ZERO_R = 3.50652975913687515e+00_wp
  real(wp), parameter :: NN_ZERO_GRAD_R(8) = [ &
    5.37888525911730220e+00_wp, 6.08118867917010952e+00_wp, &
    1.94168463895732335e-01_wp, -1.14592871120975395e-01_wp, &
    -7.58118697903084615e-03_wp, -2.33462064091936872e-02_wp, &
    -7.15683218908509500e-01_wp, -3.04767734118388867e-01_wp]

  ! --- the scaled config ---------------------------------------------------
  ! A thickness and a characteristic stiffness that are not 1.
  real(wp), parameter :: T_S = 0.05_wp
  real(wp), parameter :: CS_S = 2.5e4_wp

  real(wp), parameter :: ZERO_EPS(8) = 0.0_wp

  real(wp), parameter :: EPS_S(8) = [ &
    5.0e-2_wp, -3.0e-2_wp, 2.0e-2_wp, 2.0_wp, &
    -1.5_wp, 8.0e-1_wp, 1.0e-2_wp, -2.0e-2_wp]
    !! Every component nonzero, and the curvatures large enough that the
    !! thickness they are scaled by moves the answer by orders of
    !! magnitude rather than by rounding.

  ! NumPy, following ml-training's HyperelasticPANN step for step:
  !     eps_nd = eps with entries 4:6 (1-based) times t
  !     pot    = cs*t*(nn(eps_nd) - nn(0) - eps_nd . grad nn(0))
  !     sig    = d pot / d eps
  real(wp), parameter :: POT_S = 1.99671395590158411e+01_wp
  real(wp), parameter :: SIG_S(8) = [ &
    4.42737003202278174e+02_wp, -1.25654806957709027e+02_wp, &
    7.09916703858479110e+01_wp, 3.11867652556983055e+00_wp, &
    -2.21460765379085833e+00_wp, 6.14110117492256524e-01_wp, &
    2.89227937830338604e+01_wp, -6.61855385079519749e+01_wp]

  ! Initial section stiffness of the same model: nu from the membrane
  ! block of the Hessian at zero strain, E and G from it. The reference
  ! comes from central differences of the analytic NumPy gradient, so it is
  ! only good to a few parts in 1e10 -- hence RTOL_FD below.
  real(wp), parameter :: NU_S = 4.89169932871811042e-01_wp
  real(wp), parameter :: EMOD_S = 2.25629412599330186e+05_wp

  real(wp), parameter :: RTOL = 1.0e-12_wp
  real(wp), parameter :: RTOL_NUM = 1.0e-9_wp
    !! For quantities that come out of the whole differentiated chain. The
    !! Fortran reaches them through dual numbers and a squareplus written
    !! as exp(log()/2); NumPy reaches them through backpropagation and a
    !! native sqrt. Two float64 spellings of this net already disagree with
    !! each other by some 1e-12 relative, so anything tighter would be
    !! testing the rounding rather than the model.
  real(wp), parameter :: RTOL_FD = 1.0e-7_wp
    !! For the initial stiffness, whose reference is a central difference
    !! of the analytic gradient.
  real(wp), parameter :: FD_STEP = 1.0e-4_wp
    !! Strain step for the central differences of the response.
  real(wp), parameter :: RTOL_C0FD = 1.0e-6_wp
    !! For c0 against those central differences, whose truncation error is
    !! of order FD_STEP**2.

contains

  subroutine collect_material_pann_nd_gl_eps_to_nd_pot(testsuite)
    type(unittest_type), allocatable, intent(out) :: testsuite(:)
    testsuite = [ &
      new_unittest("load-ok", test_load_ok), &
      new_unittest("load-config", test_load_config), &
      new_unittest("load-topology", test_load_topology), &
      new_unittest("load-weight-orientation", test_load_orientation), &
      new_unittest("load-biases", test_load_biases), &
      new_unittest("normalizer-terms", test_normalizer_terms), &
      new_unittest("zero-strain-stores-no-energy", test_zero_potential), &
      new_unittest("zero-strain-carries-no-stress", test_zero_stress), &
      new_unittest("nondimensionalized-response", test_response), &
      new_unittest("initial-stiffness", test_initial_stiffness), &
      new_unittest("initial-section-stiffness", test_initial_section_stiffness), &
      new_unittest("load-unknown-slot", test_load_unknown_slot) &
      ]
  end subroutine

  ! --- tests ------------------------------------------------------------

  subroutine test_load_ok(error)
    !! The exported model loads end to end.
    type(error_type), allocatable, intent(out) :: error
    type(pann_nd_gl_eps_to_nd_pot_shell_t) :: m

    call make_mat(m, error)
    if (allocated(error)) return

    call check(error, m%nstatev, 0, "the PANN law carries no history")
  end subroutine

  subroutine test_load_config(error)
    !! The scalars come off the config block and land on the instance.
    type(error_type), allocatable, intent(out) :: error
    type(pann_nd_gl_eps_to_nd_pot_shell_t) :: m

    call make_mat(m, error)
    if (allocated(error)) return

    call check(error, m%t, T_S, "thickness from config/h", rel=.true., thr=RTOL)
    if (allocated(error)) return
    call check(error, m%cs, CS_S, "cs from config/cs", rel=.true., thr=RTOL)
    if (allocated(error)) return
    call check(error, m%rho, RHO_R, "density from config/rho", rel=.true., thr=RTOL)
  end subroutine

  subroutine test_load_topology(error)
    !! One layer per hidden width plus the output layer, chained 8 -> 128
    !! -> 128 -> 1, with the buffer size that implies.
    type(error_type), allocatable, intent(out) :: error
    type(pann_nd_gl_eps_to_nd_pot_shell_t) :: m
    integer :: i

    call make_mat(m, error)
    if (allocated(error)) return

    call check(error, size(m%net%layers), size(WIDTH_SIZES_R) + 1, "layer count")
    if (allocated(error)) return
    call check(error, m%net%n_in(), N_IN_R, "net input width")
    if (allocated(error)) return
    call check(error, m%net%n_out(), N_OUT_R, "net output width")
    if (allocated(error)) return
    call check(error, m%net%n_max, maxval([N_IN_R, WIDTH_SIZES_R, N_OUT_R]), &
               "n_max must cover the widest signal")
    if (allocated(error)) return

    do i = 1, size(WIDTH_SIZES_R)
      call check(error, m%net%layers(i)%n_out, WIDTH_SIZES_R(i), &
                 "hidden layer "//itoa(i)//" width")
      if (allocated(error)) return
    end do
  end subroutine

  subroutine test_load_orientation(error)
    !! The export stores kernels as NumPy (n_in, n_out); materials_codegen.py
    !! transposes them into linear_t's (n_out, n_in). Checking two
    !! off-diagonal entries against NumPy is what tells a correct load from
    !! a wrongly oriented one -- the shapes alone would not, once a layer is
    !! square.
    type(error_type), allocatable, intent(out) :: error
    type(pann_nd_gl_eps_to_nd_pot_shell_t) :: m

    call make_mat(m, error)
    if (allocated(error)) return

    call check(error, m%net%layers(1)%w(1, 1), W11_R, &
               "layer 1 w(1,1) should be NumPy w[0,0]", rel=.true., thr=RTOL)
    if (allocated(error)) return
    call check(error, m%net%layers(1)%w(1, 2), W12_R, &
               "layer 1 w(1,2) should be NumPy w[1,0] -- the kernel came in transposed", &
               rel=.true., thr=RTOL)
  end subroutine

  subroutine test_load_biases(error)
    !! The export gives the hidden layers a bias and the output layer none.
    !! The missing one has to arrive as zeros rather than as an unallocated
    !! component the forward pass would trip over.
    type(error_type), allocatable, intent(out) :: error
    type(pann_nd_gl_eps_to_nd_pot_shell_t) :: m
    integer :: n

    call make_mat(m, error)
    if (allocated(error)) return

    n = size(m%net%layers)

    call check(error, allocated(m%net%layers(n)%b), .true., &
               "a bias-free layer must still have b allocated")
    if (allocated(error)) return
    call check(error, all(m%net%layers(n)%b == 0.0_wp), .true., &
               "the output layer has no bias in the export, so it must be zero")
    if (allocated(error)) return

    ! The hidden ones do have one, and it is not all zeros.
    call check(error, any(m%net%layers(1)%b /= 0.0_wp), .true., &
               "layer 1 bias was not loaded")
  end subroutine

  subroutine test_normalizer_terms(error)
    !! What the load measured off the raw net at zero input. Both terms are
    !! taken with respect to the net's own (nondimensional) input, which is
    !! the space the potential subtracts them in.
    type(error_type), allocatable, intent(out) :: error
    type(pann_nd_gl_eps_to_nd_pot_shell_t) :: m
    integer :: i

    call make_mat(m, error)
    if (allocated(error)) return

    call check(error, m%nn_zero, NN_ZERO_R, "nn(0) disagrees with NumPy", &
               rel=.true., thr=RTOL)
    if (allocated(error)) return

    do i = 1, N_IN_R
      call check(error, m%nn_zero_gradient(i), NN_ZERO_GRAD_R(i), &
                 "d nn / d x_"//itoa(i)//" at zero disagrees with NumPy", &
                 rel=.true., thr=RTOL)
      if (allocated(error)) return
    end do
  end subroutine

  subroutine test_zero_potential(error)
    !! The energy normalization, end to end: an undeformed shell stores no
    !! energy. The raw net does not have this property -- nn(0) is O(1) --
    !! so this fails the moment the subtraction is dropped or measured at
    !! the wrong point.
    !!
    !! The model's scaled config makes cs*t multiply whatever is
    !! left over, so a near-miss cannot hide behind a factor of one.
    type(error_type), allocatable, intent(out) :: error
    type(pann_nd_gl_eps_to_nd_pot_shell_t) :: m
    real(wp) :: pot, sig(8)

    call make_mat(m, error)
    if (allocated(error)) return

    call eval(m, ZERO_EPS, pot, sig)

    ! Absolute, not relative: the exact answer is zero. The scale it has to
    ! be small against is the energy the same net would return without the
    ! normalization.
    call check(error, abs(pot) <= RTOL*CS_S*T_S*abs(NN_ZERO_R), .true., &
               "the potential at zero strain is not zero: "//rtoa(pot))
  end subroutine

  subroutine test_zero_stress(error)
    !! The stress normalization, end to end: an undeformed shell carries no
    !! resultants. This is the property the linear term exists for, and the
    !! one that fails if that term is subtracted in the dimensional strain
    !! space instead of the nondimensional one -- the curvature entries
    !! would then be off by exactly the thickness.
    type(error_type), allocatable, intent(out) :: error
    type(pann_nd_gl_eps_to_nd_pot_shell_t) :: m
    real(wp) :: pot, sig(8), scale
    integer :: i

    call make_mat(m, error)
    if (allocated(error)) return

    call eval(m, ZERO_EPS, pot, sig)

    do i = 1, 8
      ! Again absolute: the reference is zero, and the scale to be small
      ! against is the resultant the unnormalized net would have returned.
      scale = CS_S*T_S*abs(NN_ZERO_GRAD_R(i))
      call check(error, abs(sig(i)) <= RTOL*scale, .true., &
                 "resultant "//itoa(i)//" at zero strain is not zero: "//rtoa(sig(i)))
      if (allocated(error)) return
    end do
  end subroutine

  subroutine test_response(error)
    !! The whole chain against NumPy at a strain where every component is
    !! nonzero: encode, net, normalize, restore the dimension, differentiate.
    !!
    !! This is what pins the nondimensionalization. The curvatures, entries
    !! 4:6, are the only ones scaled by the thickness, and they are an order
    !! of magnitude larger here than the membrane strains, so scaling the
    !! wrong slice (3:6, say, which is what a 0-based convention copied
    !! straight across gives) moves these numbers well outside RTOL.
    type(error_type), allocatable, intent(out) :: error
    type(pann_nd_gl_eps_to_nd_pot_shell_t) :: m
    real(wp) :: pot, sig(8)
    integer :: i

    call make_mat(m, error)
    if (allocated(error)) return

    call eval(m, EPS_S, pot, sig)

    call check(error, pot, POT_S, "section potential disagrees with NumPy", &
               rel=.true., thr=RTOL_NUM)
    if (allocated(error)) return

    do i = 1, 8
      call check(error, sig(i), SIG_S(i), &
                 "resultant "//itoa(i)//" disagrees with NumPy", &
                 rel=.true., thr=RTOL_NUM)
      if (allocated(error)) return
    end do
  end subroutine

  subroutine test_initial_stiffness(error)
    !! The equivalent isotropic constants the element asks for are measured
    !! off the Hessian at zero strain rather than read from a file, so they
    !! have to come out of the same numbers NumPy sees -- and they have to
    !! stay consistent with each other, since the wave speed uses E and nu
    !! while the drilling penalty uses G.
    type(error_type), allocatable, intent(out) :: error
    type(pann_nd_gl_eps_to_nd_pot_shell_t) :: m

    call make_mat(m, error)
    if (allocated(error)) return

    call check(error, m%nu, NU_S, "nu from the initial membrane stiffness", &
               rel=.true., thr=RTOL_FD)
    if (allocated(error)) return
    call check(error, m%emod, EMOD_S, "E from the initial membrane stiffness", &
               rel=.true., thr=RTOL_FD)
    if (allocated(error)) return
    call check(error, m%gref, m%emod/(2.0_wp*(1.0_wp + m%nu)), &
               "gref must be the shear modulus of E and nu", &
               rel=.true., thr=RTOL)
    if (allocated(error)) return
    call check(error, m%wave_speed(), &
               sqrt(m%emod/(RHO_R*(1.0_wp - m%nu*m%nu))), &
               "wave speed must follow from E, nu and rho", &
               rel=.true., thr=RTOL)
  end subroutine

  subroutine test_initial_section_stiffness(error)
    !! c0, the full Hessian of the dimensional potential at zero strain. It
    !! must be symmetric, agree with the membrane constants E and nu measured
    !! off the same Hessian, and match central differences of the response.
    !! The last check is what pins the thickness scaling of the curvature
    !! rows and columns, which E and nu do not see.
    type(error_type), allocatable, intent(out) :: error
    type(pann_nd_gl_eps_to_nd_pot_shell_t) :: m
    real(wp) :: a11, eps(8), sigp(8), sigm(8), fd, scale, sv0(1), sv1(1)
    integer :: i, j

    call make_mat(m, error)
    if (allocated(error)) return

    ! The nested duals reach the two mixed partials along different paths,
    ! so they agree to rounding only. A coupling entry can be close to zero,
    ! so it is measured against the diagonal entries of its row and column.
    do j = 1, 8
      do i = j + 1, 8
        scale = sqrt(abs(c8(m, i, i)*c8(m, j, j)))
        call check(error, abs(c8(m, i, j) - c8(m, j, i)) <= RTOL*scale, .true., &
                   "c0("//itoa(i)//","//itoa(j)//") = "//rtoa(c8(m, i, j))// &
                   " but c0("//itoa(j)//","//itoa(i)//") = "//rtoa(c8(m, j, i)))
        if (allocated(error)) return
      end do
    end do

    a11 = m%emod*m%t/(1.0_wp - m%nu*m%nu)
    call check(error, c8(m, 1, 1), a11, "c0(1,1) must be E t / (1 - nu**2)", &
               rel=.true., thr=RTOL)
    if (allocated(error)) return
    call check(error, c8(m, 1, 2), m%nu*a11, "c0(1,2) must be nu c0(1,1)", &
               rel=.true., thr=RTOL)
    if (allocated(error)) return

    sv0 = 0.0_wp
    sv1 = 0.0_wp
    do j = 1, 8
      eps = 0.0_wp
      eps(j) = FD_STEP
      call resp(m, eps, sv0, sv1, sigp)
      eps(j) = -FD_STEP
      call resp(m, eps, sv0, sv1, sigm)
      do i = 1, 8
        fd = (sigp(i) - sigm(i))/(2.0_wp*FD_STEP)
        ! The bending block is some t**2 smaller than the membrane block, so
        ! each entry is measured against the diagonal entries of its row and
        ! column rather than against the whole matrix.
        scale = sqrt(abs(c8(m, i, i)*c8(m, j, j)))
        call check(error, abs(c8(m, i, j) - fd) <= RTOL_C0FD*scale, .true., &
                   "c0("//itoa(i)//","//itoa(j)//") = "//rtoa(c8(m, i, j))// &
                   " disagrees with the central difference "//rtoa(fd))
        if (allocated(error)) return
      end do
    end do
  end subroutine

  subroutine test_load_unknown_slot(error)
    !! A slot that holds no compiled-in PANN model is reported, not fatal.
    !! Slot 1 is compiled in, but as the linear material.
    type(error_type), allocatable, intent(out) :: error
    type(pann_nd_gl_eps_to_nd_pot_shell_t) :: m
    character(len=:), allocatable :: msg
    logical :: ok

    call m%load(LINEAR_SLOT, ok, msg)

    call check(error, ok, .false., "load must fail on a slot without a PANN model")
    if (allocated(error)) return
    call check(error, len(msg) > 0, .true., "a failed load must say why")
  end subroutine

  ! --- helpers ----------------------------------------------------------

  subroutine eval(m, eps, pot, sig)
    !! The section law at `eps`: the resultants through the public
    !! `response`, and the potential itself through the dual-number
    !! `potential`, which is the quantity `response` differentiates.
    type(pann_nd_gl_eps_to_nd_pot_shell_t), intent(in) :: m
    real(wp), intent(in) :: eps(8)
    real(wp), intent(out) :: pot, sig(8)

    type(dual1_n8) :: x(8), y
    real(wp) :: sv0(1), sv1(1)
    integer :: i

    ! Seeded with no derivative parts: only the value of the potential is
    ! wanted here, the derivatives are what `response` is for.
    do i = 1, 8
      x(i) = eps(i)
    end do
    call m%potential(x, y)
    pot = ad_value(y)

    ! Distinct arrays: sv0 is read and sv1 is written, and this law uses
    ! neither, but passing one array as both dummies would alias them.
    sv0 = 0.0_wp
    sv1 = 0.0_wp
    call resp(m, eps, sv0, sv1, sig)
  end subroutine

  subroutine make_mat(m, error)
    !! Load the compiled-in model, turning a failure into a test failure so
    !! the caller can bail out before touching `m`.
    type(pann_nd_gl_eps_to_nd_pot_shell_t), intent(out) :: m
    type(error_type), allocatable, intent(out) :: error
    character(len=:), allocatable :: msg
    logical :: ok

    call m%load(PANN_SLOT, ok, msg)
    if (.not. ok) call test_failed(error, "load failed on slot "//itoa(PANN_SLOT)//": "//msg)
  end subroutine

  pure function itoa(i) result(s)
    integer, intent(in) :: i
    character(len=:), allocatable :: s
    character(len=16) :: buf

    write (buf, '(i0)') i
    s = trim(buf)
  end function

  pure function rtoa(x) result(s)
    real(wp), intent(in) :: x
    character(len=:), allocatable :: s
    character(len=32) :: buf

    write (buf, '(es16.8)') x
    s = trim(adjustl(buf))
  end function

  pure function c8(m, i, j) result(c)
    !! Entry of c0 in the 8 strains of the law, which sit at IDX_HARD in the section's 13.
    type(pann_nd_gl_eps_to_nd_pot_shell_t), intent(in) :: m
    integer, intent(in) :: i, j
    real(wp) :: c

    c = m%c0(IDX_HARD(i), IDX_HARD(j))
  end function

  subroutine resp(m, eps8, sv0, sv1, sig8)
    !! `response` for the 8 strains of the law; the other 5 are zero and carry nothing.
    type(pann_nd_gl_eps_to_nd_pot_shell_t), intent(in) :: m
    real(wp), intent(in) :: eps8(8), sv0(:)
    real(wp), intent(inout) :: sv1(:)
    real(wp), intent(out) :: sig8(8)
    real(wp) :: eps(nsec), sig(nsec)

    eps = 0.0_wp
    eps(IDX_HARD) = eps8
    call m%response(eps, sv0, sv1, sig, 0.0_wp)
    sig8 = sig(IDX_HARD)
  end subroutine
end module
