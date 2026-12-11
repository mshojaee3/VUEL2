program vuel_dump
  !! Refactor check for the element: calls vuel on fixed curved quads under a
  !! large rigid rotation, for both material slots, and writes every output at
  !! full precision to vuel_dump.txt.
  !!
  !!     just example vuel_dump
  !!
  !! Run it before and after a change, with `just clean` in between, and
  !! compare the two dumps.
  use kinds, only: wp
  use material_registry, only: materials_init
  implicit none

  integer, parameter :: nblock = 5, nnode = 8, ndofel = 36, mcrd = 3
  integer, parameter :: nsvars = 202, nprops = 1, njprops = 1, npredef = 1
  real(wp), parameter :: h = 0.05_wp

  real(wp) :: rhs(nblock, ndofel), amass(nblock, ndofel, ndofel)
  real(wp) :: dtimeStable(nblock), svars(nblock, nsvars), energy(nblock, 12)
  real(wp) :: props(nprops), coords(nblock, nnode, mcrd)
  real(wp) :: u(nblock, ndofel), du(nblock, ndofel), v(nblock, ndofel), a(nblock, ndofel)
  real(wp) :: time(2), predef(nblock, nnode, npredef, 2), adlmag(nblock)
  real(wp) :: dMassScaleFactor(nblock)
  integer :: jprops(njprops), jElem(nblock), lflags(3)
  integer :: slot, inc, k, n, unit
  integer :: seed
  real(wp) :: Q(3, 3), th(3), d(3), xn(3), X(3)

  call materials_init()
  open(newunit=unit, file='vuel_dump.txt', status='replace')

  do slot = 1, 3
    seed = 12345
    jprops(1) = slot
    props = 0.0_wp
    jElem = [(k, k = 1, nblock)]
    time = 0.0_wp ; predef = 0.0_wp ; adlmag = 0.0_wp
    dMassScaleFactor = 1.0_wp
    du = 0.0_wp ; a = 0.0_wp ; u = 0.0_wp ; v = 0.0_wp
    svars = 0.0_wp

    ! Curved, slightly distorted quads, counterclockwise
    do k = 1, nblock
      do n = 1, 4
        X(1) = h*merge(1.0_wp, 0.0_wp, n == 2 .or. n == 3) + 0.1_wp*h*rnd(seed) + h*k
        X(2) = h*merge(1.0_wp, 0.0_wp, n == 3 .or. n == 4) + 0.1_wp*h*rnd(seed)
        X(3) = 2.0_wp*(X(1)**2 + X(2)**2) + 0.05_wp*h*rnd(seed)
        coords(k, n, :) = X
        coords(k, n + 4, :) = X ! the companion node
      end do
    end do

    lflags = [1, 1, 1]
    call vuel(nblock, rhs, amass, dtimeStable, svars, nsvars, energy, &
              nnode, ndofel, props, nprops, jprops, njprops, &
              coords, mcrd, u, du, v, a, 1, jElem, &
              time, 1.0_wp, 1.0e-6_wp, 1.0e-6_wp, 1, 1, &
              lflags, dMassScaleFactor, predef, npredef, 1, adlmag)
    write(unit, '(a,i0)') 'mass slot ', slot
    write(unit, '(es25.17e3)') amass

    do inc = 1, 2
      th = real(inc, wp)*[0.7_wp, -0.4_wp, 1.1_wp]
      call rodrigues(th, Q)
      do k = 1, nblock
        do n = 1, 4
          X = coords(k, n, :)
          d = 1.0e-3_wp*h*[rnd(seed), rnd(seed), rnd(seed)]
          xn = matmul(Q, X + d) + [0.01_wp, -0.02_wp, 0.03_wp]
          u(k, 6*(n-1)+1:6*(n-1)+3) = xn - X
          u(k, 6*(n-1)+4:6*(n-1)+6) = th + 1.0e-3_wp*[rnd(seed), rnd(seed), rnd(seed)]
          v(k, 6*(n-1)+1:6*(n-1)+3) = 0.1_wp*[rnd(seed), rnd(seed), rnd(seed)]
          v(k, 6*(n-1)+4:6*(n-1)+6) = [rnd(seed), rnd(seed), rnd(seed)]
          du(k, 6*(n-1)+4:6*(n-1)+6) = 1.0e-2_wp*real(n, wp)*th
          ! the soft rotation of the companion node
          u(k, 24+3*(n-1)+1:24+3*(n-1)+3) = th + 1.0e-3_wp*[rnd(seed), rnd(seed), rnd(seed)]
          v(k, 24+3*(n-1)+1:24+3*(n-1)+3) = [rnd(seed), rnd(seed), rnd(seed)]
          du(k, 24+3*(n-1)+1:24+3*(n-1)+3) = 2.0e-2_wp*real(n, wp)*th
        end do
      end do
      lflags = [1, 1, 2]
      call vuel(nblock, rhs, amass, dtimeStable, svars, nsvars, energy, &
                nnode, ndofel, props, nprops, jprops, njprops, &
                coords, mcrd, u, du, v, a, 1, jElem, &
                time, 1.0_wp, 1.0e-6_wp, 1.0e-6_wp, 1, inc, &
                lflags, dMassScaleFactor, predef, npredef, 1, adlmag)
      write(unit, '(a,i0,a,i0)') 'force slot ', slot, ' inc ', inc
      write(unit, '(es25.17e3)') rhs
      write(unit, '(es25.17e3)') energy
      write(unit, '(es25.17e3)') dtimeStable
      write(unit, '(es25.17e3)') svars
    end do
  end do
  close(unit)

contains

  real(wp) function rnd(s)
    !! Deterministic uniform value in [-1, 1).
    integer, intent(inout) :: s
    s = int(modulo(48271_8*int(s, 8), 2147483647_8))
    rnd = 2.0_wp*real(s, wp)/2147483647.0_wp - 1.0_wp
  end function

  subroutine rodrigues(th, Q)
    real(wp), intent(in) :: th(3)
    real(wp), intent(out) :: Q(3, 3)
    real(wp) :: ang, K(3, 3), I3(3, 3)
    integer :: i
    ang = norm2(th)
    K = 0.0_wp
    K(1, 2) = -th(3) ; K(1, 3) =  th(2)
    K(2, 1) =  th(3) ; K(2, 3) = -th(1)
    K(3, 1) = -th(2) ; K(3, 2) =  th(1)
    K = K/ang
    I3 = 0.0_wp
    do i = 1, 3
      I3(i, i) = 1.0_wp
    end do
    Q = I3 + sin(ang)*K + (1.0_wp - cos(ang))*matmul(K, K)
  end subroutine
end program

subroutine xplb_abqerr(code, msg, intv, realv, charv)
  use, intrinsic :: iso_fortran_env, only: error_unit
  implicit none
  integer, intent(in) :: code
  character(len=*), intent(in) :: msg
  integer, intent(in) :: intv(*)
  double precision, intent(in) :: realv(*)
  character(len=8), intent(in) :: charv(*)
  write(error_unit, '(a,i0,a,a)') 'xplb_abqerr stub: severity ', code, ': ', trim(msg)
  if (code <= -2) error stop 1
end subroutine
