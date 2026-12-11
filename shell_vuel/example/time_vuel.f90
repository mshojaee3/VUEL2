program time_vuel
  !! Times the element's internal-force call, per element, for both material
  !! slots.
  !!
  !!     just example time_vuel
  !!
  !! One block of curved quads with a small deformation and velocity, called
  !! repeatedly with the same state; the best of a few runs is reported. For
  !! a before/after number, run it at HEAD and with the change, with
  !! `just clean` in between.
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use, intrinsic :: iso_c_binding, only: c_int
  use kinds, only: wp
  use material_registry, only: materials_init
  implicit none

  integer, parameter :: nblock = 136, nnode = 8, ndofel = 36, mcrd = 3
  integer, parameter :: nsvars = 202, nprops = 1, njprops = 1, npredef = 1
  integer, parameter :: NCALL = 200, NREP = 3
  real(wp), parameter :: h = 0.05_wp

  real(wp) :: rhs(nblock, ndofel)
  real(wp), allocatable :: amass(:, :, :)
    !! Allocatable: under /Qauto a (136, 36, 36) local overflows the stack.
  real(wp) :: dtimeStable(nblock), svars(nblock, nsvars), energy(nblock, 12)
  real(wp) :: props(nprops), coords(nblock, nnode, mcrd)
  real(wp) :: u(nblock, ndofel), du(nblock, ndofel), v(nblock, ndofel), a(nblock, ndofel)
  real(wp) :: time(2), predef(nblock, nnode, npredef, 2), adlmag(nblock)
  real(wp) :: dMassScaleFactor(nblock)
  integer :: jprops(njprops), jElem(nblock), lflags(3)
  integer :: slot, k, n, i, rep, corner
  integer(int64) :: c0, c1, rate
  real(real64) :: best

  ! QueryPerformanceCounter, not system_clock: under ifort on Windows
  ! system_clock advances in steps of 1 ms or more.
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

  allocate (amass(nblock, ndofel, ndofel))
  call materials_init()

  write (*, '(a,i0,a,i0,a,i0,a)') 'internal-force call, ', nblock, ' elements, ', &
    NCALL, ' calls, best of ', NREP, ' runs'
  do slot = 1, 3
    jprops(1) = slot
    props = 0.0_wp
    jElem = [(k, k = 1, nblock)]
    time = 0.0_wp; predef = 0.0_wp; adlmag = 0.0_wp
    dMassScaleFactor = 1.0_wp
    du = 0.0_wp; a = 0.0_wp; svars = 0.0_wp

    ! A row of quads on a curved strip, so the element is not flat.
    do k = 1, nblock
      do n = 1, nnode
        ! The companion nodes 5:8 sit on the corners
        corner = mod(n - 1, 4) + 1
        coords(k, n, 1) = h*merge(1.0_wp, 0.0_wp, corner == 2 .or. corner == 3) + h*k
        coords(k, n, 2) = h*merge(1.0_wp, 0.0_wp, corner == 3 .or. corner == 4)
        coords(k, n, 3) = 0.1_wp*coords(k, n, 1)**2
      end do
    end do
    do k = 1, ndofel
      u(:, k) = 1.0e-3_wp*sin(real(k, wp))
      v(:, k) = 1.0e-2_wp*cos(real(k, wp))
    end do

    lflags = [1, 1, 2]
    best = huge(1.0_real64)
    do rep = 1, NREP
      if (QueryPerformanceCounter(c0) == 0) c0 = 0
      do i = 1, NCALL
        call vuel(nblock, rhs, amass, dtimeStable, svars, nsvars, energy, &
                  nnode, ndofel, props, nprops, jprops, njprops, &
                  coords, mcrd, u, du, v, a, 1, jElem, &
                  time, 1.0_wp, 1.0e-6_wp, 1.0e-6_wp, 1, 1, &
                  lflags, dMassScaleFactor, predef, npredef, 1, adlmag)
      end do
      if (QueryPerformanceCounter(c1) == 0) c1 = 0
      if (QueryPerformanceFrequency(rate) == 0) rate = 1
      best = min(best, real(c1 - c0, real64)/real(rate, real64))
    end do
    write (*, '(a,i0,a,f8.2,a)') 'slot ', slot, ': ', &
      1.0e6_real64*best/real(NCALL*nblock, real64), ' us per element'
  end do

end program

subroutine xplb_abqerr(code, msg, intv, realv, charv)
  !! Stub for the Abaqus message routine; the timing does not need messages.
  implicit none
  integer, intent(in) :: code
  character(len=*), intent(in) :: msg
  integer, intent(in) :: intv(*)
  double precision, intent(in) :: realv(*)
  character(len=8), intent(in) :: charv(*)
end subroutine
