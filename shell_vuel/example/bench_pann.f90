program bench_pann
  !! Times the compiled-in PANN net at each derivative order.
  !!
  !!     just example bench_pann
  !!
  !! The section law is a potential in eight generalized strains and its
  !! resultants are that potential's gradient, so this measures the thing
  !! `response` actually pays for, over the whole net -- affine layers and
  !! activations both, on the model the current materials.json compiles in.
  !!
  !!   value       `forward` on reals, as the floor.
  !!   gradient    `forward` on dual1_n8, seeded in all eight directions:
  !!               the value and the whole gradient.
  !!   hessian     `forward` on dual2_n8: value, gradient and Hessian, as
  !!               the load time computes the initial stiffness.
  !!
  !! `material%response` is timed too, as the per-material-point cost the
  !! element sees: the gradient plus the nondimensionalization and the
  !! normalization, which are O(n_eps) against the net's O(width**2).
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use, intrinsic :: iso_c_binding, only: c_int
  use kinds, only: wp
  use material_base, only: nsec, IDX_HARD
  use forward_ad, only: dual1_n8, dual2_n8, ad_seed, ad_value, ad_grad, &
                        assignment(=)
  use material_pann_nd_gl_eps_to_nd_pot, only: pann_nd_gl_eps_to_nd_pot_shell_t
  implicit none

  integer, parameter :: PANN_SLOT = 2
  integer, parameter :: N_EPS = 8
  integer, parameter :: NREP = 3
  integer, parameter :: NCALL = 20000
  integer, parameter :: NCALL_HESS = NCALL/10
    !! Second order is an order of magnitude slower; fewer calls keep the
    !! run short. Times are reported per call either way.

  type(pann_nd_gl_eps_to_nd_pot_shell_t) :: m
  character(len=:), allocatable :: msg
  logical :: ok
  integer(int64) :: clock0
  integer :: rep
  real(real64) :: t_val, t_grd, t_hes, t_rsp
  real(real64) :: b_val, b_grd, b_hes, b_rsp

  interface
    function QueryPerformanceCounter(count) bind(C, name='QueryPerformanceCounter')
      import :: c_int, int64
      integer(int64), intent(out) :: count
      integer(c_int) :: QueryPerformanceCounter
    end function
    function QueryPerformanceFrequency(freq) bind(C, name='QueryPerformanceFrequency')
      import :: c_int, int64
      integer(int64), intent(out) :: freq
      integer(c_int) :: QueryPerformanceFrequency
    end function
  end interface

  call m%load(PANN_SLOT, ok, msg)
  if (.not. ok) then
    write (*, '(a)') 'load failed on slot 2: '//msg
    error stop 1
  end if

  write (*, '(a)') 'PANN net, derivatives in 8 generalized strains'
  write (*, '(a,i0,a,i0,a,i0,a,i0)') 'net: ', m%net%n_in(), ' -> ', &
    m%net%n_max, ' -> ... -> ', m%net%n_out(), ', layers: ', size(m%net%layers)
  write (*, '(a,i0,a)') 'reals are ', storage_size(1.0_wp), '-bit'

  call run(m, b_val, b_grd, b_hes, b_rsp)
  do rep = 2, NREP
    call run(m, t_val, t_grd, t_hes, t_rsp)
    b_val = min(b_val, t_val); b_grd = min(b_grd, t_grd)
    b_hes = min(b_hes, t_hes); b_rsp = min(b_rsp, t_rsp)
  end do

  write (*, '(a)') ''
  write (*, '(a28,a14,a12)') '', 'us/call', 'x value'
  write (*, '(a)') repeat('-', 54)
  write (*, '(a28,f14.4)') 'value, real', 1.0e6_real64*b_val
  write (*, '(a28,f14.4,f12.2)') 'gradient, dual1_n8', 1.0e6_real64*b_grd, b_grd/b_val
  write (*, '(a28,f14.4,f12.2)') 'hessian, dual2_n8', 1.0e6_real64*b_hes, b_hes/b_val
  write (*, '(a28,f14.4,f12.2)') 'material%response', 1.0e6_real64*b_rsp, b_rsp/b_val
  write (*, '(a,i0,a,i0,a,i0,a)') 'best of ', NREP, ' runs, ', NCALL, &
    ' calls per block (', NCALL_HESS, ' for the hessian).'

contains

  subroutine run(m, t_val, t_grd, t_hes, t_rsp)
    !! One block per row; each time is per call.
    type(pann_nd_gl_eps_to_nd_pot_shell_t), intent(in) :: m
    real(real64), intent(out) :: t_val, t_grd, t_hes, t_rsp

    real(wp) :: x(N_EPS), g(N_EPS), h(N_EPS, N_EPS), xs(nsec), sig(nsec)
    real(wp) :: v, sink
    real(wp) :: sv0(1), sv1(1)
    real(wp) :: yr(m%net%n_out())
    integer :: i

    ! A deformed state, not the undeformed one: at zero strain the
    ! activations sit at a single point and the timing would not be
    ! representative.
    do i = 1, N_EPS
      x(i) = 0.01_wp*sin(real(i, wp))
    end do

    ! --- warm up ---------------------------------------------------------
    do i = 1, 50
      call gradient(m, x, v, g)
    end do

    sink = 0.0_wp

    call tic()
    do i = 1, NCALL
      x(1) = 0.01_wp + 1.0e-9_wp*real(i, wp)
      call m%net%forward(x, yr)
      sink = sink + yr(1)
    end do
    t_val = toc()/NCALL

    call tic()
    do i = 1, NCALL
      x(1) = 0.01_wp + 1.0e-9_wp*real(i, wp)
      call gradient(m, x, v, g)
      sink = sink + g(1)
    end do
    t_grd = toc()/NCALL

    call tic()
    do i = 1, NCALL_HESS
      x(1) = 0.01_wp + 1.0e-9_wp*real(i, wp)
      call hessian(m, x, h)
      sink = sink + h(1, 1)
    end do
    t_hes = toc()/NCALL_HESS

    sv0 = 0.0_wp
    sv1 = 0.0_wp
    call tic()
    do i = 1, NCALL
      x(1) = 0.01_wp + 1.0e-9_wp*real(i, wp)
      xs = 0.0_wp
      xs(IDX_HARD) = x
      call m%response(xs, sv0, sv1, sig, 0.0_wp)
      sink = sink + sig(1)
    end do
    t_rsp = toc()/NCALL

    ! Keeps every loop above alive under any optimiser.
    if (sink == 1.234e30_wp) write (*, '(a)') 'unreachable'
  end subroutine

  subroutine gradient(m, x, val, g)
    !! Value and gradient of the net, from one call on dual1_n8.
    type(pann_nd_gl_eps_to_nd_pot_shell_t), intent(in) :: m
    real(wp), intent(in) :: x(N_EPS)
    real(wp), intent(out) :: val, g(N_EPS)

    type(dual1_n8) :: xd(N_EPS), yd(m%net%n_out())

    call ad_seed(xd, x)
    call m%net%forward(xd, yd)

    val = ad_value(yd(1))
    g = ad_grad(yd(1))
  end subroutine

  subroutine hessian(m, x, h)
    !! Hessian of the net, from one call on dual2_n8.
    use forward_ad, only: ad_hess
    type(pann_nd_gl_eps_to_nd_pot_shell_t), intent(in) :: m
    real(wp), intent(in) :: x(N_EPS)
    real(wp), intent(out) :: h(N_EPS, N_EPS)

    type(dual2_n8) :: xd(N_EPS), yd(m%net%n_out())

    call ad_seed(xd, x)
    call m%net%forward(xd, yd)

    h = ad_hess(yd(1))
  end subroutine

  ! QueryPerformanceCounter, not system_clock: under ifort on Windows
  ! system_clock advances in steps of 1 ms or more, which is as long as a
  ! whole block on a small net.
  subroutine tic()
    if (QueryPerformanceCounter(clock0) == 0) clock0 = 0
  end subroutine

  function toc() result(secs)
    real(real64) :: secs
    integer(int64) :: c1, rate

    if (QueryPerformanceCounter(c1) == 0) c1 = 0
    if (QueryPerformanceFrequency(rate) == 0) rate = 1
    secs = real(c1 - clock0, real64)/real(rate, real64)
  end function

end program
