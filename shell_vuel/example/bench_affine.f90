module bench_affine_ref
  !! Lane-wise reference for an affine layer on a dual signal.
  !!
  !! A real matrix acts on each dual component independently, so every lane
  !! of the output is one real matvec, and only the value lane carries the
  !! bias. Written out here so the timed variants are checked against
  !! something that shares no code with them.
  use kinds, only: wp
  implicit none
  private
  public :: ref_lane

contains

  subroutine ref_lane(w, b, x, y, with_bias)
    real(wp), intent(in) :: w(:, :), b(:), x(:)
    real(wp), intent(out) :: y(:)
    logical, intent(in) :: with_bias

    integer :: i, j

    do i = 1, size(w, 1)
      y(i) = 0.0_wp
      if (with_bias) y(i) = b(i)
    end do

    do j = 1, size(w, 2)
      do i = 1, size(w, 1)
        y(i) = y(i) + w(i, j)*x(j)
      end do
    end do
  end subroutine

end module

module bench_affine_kernels
  !! Four spellings of `y = W x + b` for a dual signal, at first and second
  !! order, so they can be timed against each other in one run.
  !!
  !!   strided  recursion over component sections. `x%d(i)` is a section of
  !!            stride 9 (or 81) reals, and an assumed-shape dummy takes it
  !!            without copying, so the kernel loops at that stride.
  !!   contig   the same with `contiguous` dummies, which forces copy-in and
  !!            copy-out and restores unit stride inside the kernel.
  !!   inline   no sections at all: one element of the dual array per inner
  !!            iteration, its components updated in place.
  !!   axpy     the same traversal, with the component update expressed as
  !!            an elemental subroutine that recurses through the orders.
  !!
  !! The entry points are NOINLINE so that none of them gets an inlining
  !! advantage over the library's `affine`, which lives in another
  !! translation unit. Their internal helpers are left inlinable, as the
  !! library's are.
  use kinds, only: wp
  use forward_ad
  implicit none
  private
  public :: a1_strided, a2_strided
  public :: a1_contig, a2_contig
  public :: a1_inline, a2_inline
  public :: a1_axpy, a2_axpy

  interface axpy
    module procedure axpy_r, axpy_d1, axpy_d2
  end interface

contains

  ! =====================================================================
  ! strided: recursion over component sections

  pure subroutine mvs_r(w, b, x, y)
    real(wp), intent(in) :: w(:, :), b(:), x(:)
    real(wp), intent(out) :: y(:)
    integer :: i, j

    do i = 1, size(w, 1)
      y(i) = b(i)
    end do
    do j = 1, size(w, 2)
      do i = 1, size(w, 1)
        y(i) = y(i) + w(i, j)*x(j)
      end do
    end do
  end subroutine

  pure subroutine mvs_r0(w, x, y)
    real(wp), intent(in) :: w(:, :), x(:)
    real(wp), intent(out) :: y(:)
    integer :: i, j

    do i = 1, size(w, 1)
      y(i) = 0.0_wp
    end do
    do j = 1, size(w, 2)
      do i = 1, size(w, 1)
        y(i) = y(i) + w(i, j)*x(j)
      end do
    end do
  end subroutine

  pure subroutine a1_strided(w, b, x, y)
    real(wp), intent(in) :: w(:, :), b(:)
    type(dual1_n8), intent(in) :: x(:)
    type(dual1_n8), intent(out) :: y(:)
    !DIR$ ATTRIBUTES NOINLINE :: a1_strided
    integer :: i

    call mvs_r(w, b, x%v, y%v)
    do i = 1, 8
      call mvs_r0(w, x%d(i), y%d(i))
    end do
  end subroutine

  pure subroutine l1_strided(w, x, y)
    real(wp), intent(in) :: w(:, :)
    type(dual1_n8), intent(in) :: x(:)
    type(dual1_n8), intent(out) :: y(:)
    integer :: i

    call mvs_r0(w, x%v, y%v)
    do i = 1, 8
      call mvs_r0(w, x%d(i), y%d(i))
    end do
  end subroutine

  pure subroutine a2_strided(w, b, x, y)
    real(wp), intent(in) :: w(:, :), b(:)
    type(dual2_n8), intent(in) :: x(:)
    type(dual2_n8), intent(out) :: y(:)
    !DIR$ ATTRIBUTES NOINLINE :: a2_strided
    integer :: i

    call a1_strided(w, b, x%v, y%v)
    do i = 1, 8
      call l1_strided(w, x%d(i), y%d(i))
    end do
  end subroutine

  ! =====================================================================
  ! contig: the same, with contiguous dummies

  pure subroutine mvc_r(w, b, x, y)
    real(wp), intent(in), contiguous :: w(:, :), b(:), x(:)
    real(wp), intent(out), contiguous :: y(:)
    integer :: i, j

    do i = 1, size(w, 1)
      y(i) = b(i)
    end do
    do j = 1, size(w, 2)
      do i = 1, size(w, 1)
        y(i) = y(i) + w(i, j)*x(j)
      end do
    end do
  end subroutine

  pure subroutine mvc_r0(w, x, y)
    real(wp), intent(in), contiguous :: w(:, :), x(:)
    real(wp), intent(out), contiguous :: y(:)
    integer :: i, j

    do i = 1, size(w, 1)
      y(i) = 0.0_wp
    end do
    do j = 1, size(w, 2)
      do i = 1, size(w, 1)
        y(i) = y(i) + w(i, j)*x(j)
      end do
    end do
  end subroutine

  pure subroutine a1_contig(w, b, x, y)
    real(wp), intent(in) :: w(:, :), b(:)
    type(dual1_n8), intent(in) :: x(:)
    type(dual1_n8), intent(out) :: y(:)
    !DIR$ ATTRIBUTES NOINLINE :: a1_contig
    integer :: i

    call mvc_r(w, b, x%v, y%v)
    do i = 1, 8
      call mvc_r0(w, x%d(i), y%d(i))
    end do
  end subroutine

  pure subroutine l1_contig(w, x, y)
    real(wp), intent(in) :: w(:, :)
    type(dual1_n8), intent(in) :: x(:)
    type(dual1_n8), intent(out) :: y(:)
    integer :: i

    call mvc_r0(w, x%v, y%v)
    do i = 1, 8
      call mvc_r0(w, x%d(i), y%d(i))
    end do
  end subroutine

  pure subroutine a2_contig(w, b, x, y)
    real(wp), intent(in) :: w(:, :), b(:)
    type(dual2_n8), intent(in) :: x(:)
    type(dual2_n8), intent(out) :: y(:)
    !DIR$ ATTRIBUTES NOINLINE :: a2_contig
    integer :: i

    call a1_contig(w, b, x%v, y%v)
    do i = 1, 8
      call l1_contig(w, x%d(i), y%d(i))
    end do
  end subroutine

  ! =====================================================================
  ! inline: one dual element per inner iteration, components in place

  pure subroutine a1_inline(w, b, x, y)
    real(wp), intent(in) :: w(:, :), b(:)
    type(dual1_n8), intent(in) :: x(:)
    type(dual1_n8), intent(out) :: y(:)
    !DIR$ ATTRIBUTES NOINLINE :: a1_inline
    integer :: i, j

    y(1:size(w, 1)) = b(1:size(w, 1))
    do j = 1, size(w, 2)
      do i = 1, size(w, 1)
        y(i)%v = y(i)%v + w(i, j)*x(j)%v
        y(i)%d = y(i)%d + w(i, j)*x(j)%d
      end do
    end do
  end subroutine

  pure subroutine a2_inline(w, b, x, y)
    real(wp), intent(in) :: w(:, :), b(:)
    type(dual2_n8), intent(in) :: x(:)
    type(dual2_n8), intent(out) :: y(:)
    !DIR$ ATTRIBUTES NOINLINE :: a2_inline
    integer :: i, j

    y(1:size(w, 1)) = b(1:size(w, 1))
    do j = 1, size(w, 2)
      do i = 1, size(w, 1)
        y(i)%v = y(i)%v + w(i, j)*x(j)%v
        y(i)%d = y(i)%d + w(i, j)*x(j)%d
      end do
    end do
  end subroutine

  ! =====================================================================
  ! axpy: the same traversal, update through an elemental subroutine

  elemental subroutine axpy_r(a, x, y)
    real(wp), intent(in) :: a, x
    real(wp), intent(inout) :: y

    y = y + a*x
  end subroutine

  elemental subroutine axpy_d1(a, x, y)
    real(wp), intent(in) :: a
    type(dual1_n8), intent(in) :: x
    type(dual1_n8), intent(inout) :: y

    call axpy(a, x%v, y%v)
    call axpy(a, x%d, y%d)
  end subroutine

  elemental subroutine axpy_d2(a, x, y)
    real(wp), intent(in) :: a
    type(dual2_n8), intent(in) :: x
    type(dual2_n8), intent(inout) :: y

    call axpy(a, x%v, y%v)
    call axpy(a, x%d, y%d)
  end subroutine

  pure subroutine a1_axpy(w, b, x, y)
    real(wp), intent(in) :: w(:, :), b(:)
    type(dual1_n8), intent(in) :: x(:)
    type(dual1_n8), intent(out) :: y(:)
    !DIR$ ATTRIBUTES NOINLINE :: a1_axpy
    integer :: i, j

    y(1:size(w, 1)) = b(1:size(w, 1))
    do j = 1, size(w, 2)
      do i = 1, size(w, 1)
        call axpy(w(i, j), x(j), y(i))
      end do
    end do
  end subroutine

  pure subroutine a2_axpy(w, b, x, y)
    real(wp), intent(in) :: w(:, :), b(:)
    type(dual2_n8), intent(in) :: x(:)
    type(dual2_n8), intent(out) :: y(:)
    !DIR$ ATTRIBUTES NOINLINE :: a2_axpy
    integer :: i, j

    y(1:size(w, 1)) = b(1:size(w, 1))
    do j = 1, size(w, 2)
      do i = 1, size(w, 1)
        call axpy(w(i, j), x(j), y(i))
      end do
    end do
  end subroutine

end module

program bench_affine
  !! Times one affine layer, `y = W x + b`, on a dual signal.
  !!
  !!     just example bench_affine
  !!
  !! Four spellings of the layer (see bench_affine_kernels) at first and
  !! second order, plus two anchors:
  !!
  !!   lib       forward_ad's `affine` as the library has it today.
  !!   real      linear_forward_r, one lane. The floor.
  !!
  !! A lane is one real carried through the layer, so ns/lane is what makes
  !! the two orders comparable: dual1_n8 has 9 and dual2_n8 has 81.
  !!
  !! Every variant is checked lane by lane against bench_affine_ref before
  !! anything is timed.
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use kinds, only: wp
  use nn_linear, only: linear_t
  use forward_ad, only: dual1_n8, dual2_n8, affine
  use bench_affine_kernels
  use bench_affine_ref, only: ref_lane
  implicit none

  integer, parameter :: NSHAPE = 4
  integer, parameter :: N_IN(NSHAPE) = [8, 32, 32, 128]
  integer, parameter :: N_OUT(NSHAPE) = [32, 32, 1, 128]
  integer, parameter :: NREP = 3

  integer, parameter :: NV = 5
    !! Variants per order: strided, contig, inline, axpy, lib.
  character(len=7), parameter :: VNAME(NV) = &
    [character(len=7) :: 'strided', 'contig', 'inline', 'axpy', 'lib']

  integer, parameter :: NDIR = 8
  integer, parameter :: LANES(2) = [1 + NDIR, (1 + NDIR)*(1 + NDIR)]

  real(real64), parameter :: TARGET_MACS = 1.0e8_real64
    !! Calls per timed block, chosen to hold the work roughly constant
    !! across shapes so a row's numbers are comparable, and high enough
    !! that a block lasts long enough for the clock to resolve it: at 1 ms
    !! per tick, a 30 ms block is already quantized to 3%.
  integer, parameter :: NCALL_CAP = 500000
    !! Keeps the narrow shapes, where TARGET_MACS alone would ask for
    !! millions of calls, from dominating the runtime.

  integer(int64) :: clock0, tick_rate
  integer :: s, rep, v, ncall1(NSHAPE), ncall2(NSHAPE), n_i, n_o
  real(real64) :: t1(NV), t2(NV), t_re
  real(real64) :: b1(NV, NSHAPE), b2(NV, NSHAPE)
  real(real64) :: b_re(NSHAPE)
  real(wp) :: dmax
  character(len=10) :: label

  dmax = 0.0_wp

  call system_clock(count_rate=tick_rate)
  write (*, '(a)') 'one affine layer, y = W x + b'
  write (*, '(a,i0,a)') 'reals are ', storage_size(1.0_wp), '-bit'
  write (*, '(a,i0,a)') 'clock ticks at ', tick_rate, '/s'

  do s = 1, NSHAPE
    n_i = N_IN(s)
    n_o = N_OUT(s)
    ncall1(s) = min(NCALL_CAP, max(5000, int(TARGET_MACS/real(n_i*n_o, real64))))
    ! One second-order call carries nine times the lanes of a first-order
    ! one, so nine times fewer of them fill a timed block of the same
    ! length.
    ncall2(s) = max(1000, ncall1(s)/9)

    call time_one(n_i, n_o, ncall1(s), ncall2(s), dmax, b1(:, s), b2(:, s), b_re(s))
    do rep = 2, NREP
      call time_one(n_i, n_o, ncall1(s), ncall2(s), dmax, t1, t2, t_re)
      do v = 1, NV
        b1(v, s) = min(b1(v, s), t1(v))
        b2(v, s) = min(b2(v, s), t2(v))
      end do
      b_re(s) = min(b_re(s), t_re)
    end do
  end do

  call table('order 1 -- dual1_n8, 9 lanes', b1, LANES(1), ncall1)
  call table('order 2 -- dual2_n8, 81 lanes', b2, LANES(2), ncall2)

  write (*, '(a)') ''
  write (*, '(a)') 'floor: one real matvec'
  write (*, '(a10,a12,a12)') 'layer', 'real', 'real'
  write (*, '(a10,a12,a12)') '', 'us/call', 'ns/lane'
  write (*, '(a)') repeat('-', 34)
  do s = 1, NSHAPE
    write (label, '(i0,a,i0)') N_IN(s), 'x', N_OUT(s)
    write (*, '(a10,f12.4,f12.2)') adjustr(label), &
      1.0e6_real64*b_re(s)/ncall1(s), 1.0e9_real64*b_re(s)/ncall1(s)
  end do

  write (*, '(a)') ''
  write (*, '(a,es10.2)') 'largest lane difference against the reference: ', dmax
  write (*, '(a,i0,a)') 'best of ', NREP, ' runs; times are per call to one layer.'

contains

  subroutine table(title, b, lanes, ncall)
    character(len=*), intent(in) :: title
    real(real64), intent(in) :: b(NV, NSHAPE)
    integer, intent(in) :: lanes, ncall(NSHAPE)

    integer :: s, v

    write (*, '(a)') ''
    write (*, '(a)') title
    write (*, '(a10,a9,5a11,a3,5a9)') 'layer', 'calls', &
      (VNAME(v), v=1, NV), ' | ', (VNAME(v), v=1, NV)
    write (*, '(a10,a9,5a11,a3,5a9)') '', '', ('us/call', v=1, NV), ' | ', &
      ('ns/lane', v=1, NV)
    write (*, '(a)') repeat('-', 120)
    do s = 1, NSHAPE
      write (label, '(i0,a,i0)') N_IN(s), 'x', N_OUT(s)
      write (*, '(a10,i9,5f11.4,a3,5f9.2)') adjustr(label), ncall(s), &
        (1.0e6_real64*b(v, s)/ncall(s), v=1, NV), ' | ', &
        (1.0e9_real64*b(v, s)/(ncall(s)*lanes), v=1, NV)
    end do
  end subroutine

  subroutine time_one(n_i, n_o, ncall1, ncall2, dmax, t1, t2, t_re)
    integer, intent(in) :: n_i, n_o, ncall1, ncall2
    real(wp), intent(inout) :: dmax
    real(real64), intent(out) :: t1(NV), t2(NV), t_re

    type(linear_t) :: layer
    real(wp) :: w(n_o, n_i), bias(n_o)
    type(dual1_n8) :: x1(n_i), y1(n_o)
    type(dual2_n8) :: xh(n_i), yh(n_o)
    real(wp) :: xr(n_i), yr(n_o), xl(n_i), yl(n_o)
    character(len=:), allocatable :: msg
    logical :: ok
    integer :: i, j, p, q
    real(wp) :: sink

    ! Deterministic, so a rerun is comparable and nothing depends on a seed.
    do j = 1, n_i
      do i = 1, n_o
        w(i, j) = 0.1_wp*sin(real(3*i + 7*j, wp))
      end do
    end do
    do i = 1, n_o
      bias(i) = 0.01_wp*cos(real(i, wp))
    end do

    ! One distinct value per (input, lane), so a variant that crossed two
    ! lanes would not agree with the reference by accident.
    do j = 1, n_i
      x1(j)%v = lane(j, 0)
      do p = 1, NDIR
        x1(j)%d(p) = lane(j, p)
      end do

      xh(j)%v%v = lane(j, 0)
      do p = 1, NDIR
        xh(j)%v%d(p) = lane(j, p)
        xh(j)%d(p)%v = lane(j, NDIR + p)
        do q = 1, NDIR
          xh(j)%d(p)%d(q) = lane(j, 2*NDIR + NDIR*(p - 1) + q)
        end do
      end do
    end do

    call layer%init(w, bias, ok, msg)
    if (.not. ok) then
      write (*, '(a)') 'layer init failed: '//msg
      error stop 1
    end if

    ! --- lane by lane against the reference, before anything is timed ----
    call a1_strided(w, bias, x1, y1); call check1(w, bias, x1, y1, dmax)
    call a1_contig(w, bias, x1, y1); call check1(w, bias, x1, y1, dmax)
    call a1_inline(w, bias, x1, y1); call check1(w, bias, x1, y1, dmax)
    call a1_axpy(w, bias, x1, y1); call check1(w, bias, x1, y1, dmax)
    call affine(w, bias, x1, y1); call check1(w, bias, x1, y1, dmax)

    call a2_strided(w, bias, xh, yh); call check2(w, bias, xh, yh, dmax)
    call a2_contig(w, bias, xh, yh); call check2(w, bias, xh, yh, dmax)
    call a2_inline(w, bias, xh, yh); call check2(w, bias, xh, yh, dmax)
    call a2_axpy(w, bias, xh, yh); call check2(w, bias, xh, yh, dmax)
    call affine(w, bias, xh, yh); call check2(w, bias, xh, yh, dmax)

    ! --- warm up --------------------------------------------------------
    xr = x1%v
    do i = 1, 100
      call a1_axpy(w, bias, x1, y1)
      call a2_axpy(w, bias, xh, yh)
      call layer%forward(xr, yr)
    end do

    sink = 0.0_wp

    ! --- order 1 ---------------------------------------------------------
    call tic()
    do i = 1, ncall1
      x1(1)%v = 0.5_wp + 1.0e-9_wp*real(i, wp)
      call a1_strided(w, bias, x1, y1)
      sink = sink + y1(1)%d(1)
    end do
    t1(1) = toc()

    call tic()
    do i = 1, ncall1
      x1(1)%v = 0.5_wp + 1.0e-9_wp*real(i, wp)
      call a1_contig(w, bias, x1, y1)
      sink = sink + y1(1)%d(1)
    end do
    t1(2) = toc()

    call tic()
    do i = 1, ncall1
      x1(1)%v = 0.5_wp + 1.0e-9_wp*real(i, wp)
      call a1_inline(w, bias, x1, y1)
      sink = sink + y1(1)%d(1)
    end do
    t1(3) = toc()

    call tic()
    do i = 1, ncall1
      x1(1)%v = 0.5_wp + 1.0e-9_wp*real(i, wp)
      call a1_axpy(w, bias, x1, y1)
      sink = sink + y1(1)%d(1)
    end do
    t1(4) = toc()

    call tic()
    do i = 1, ncall1
      x1(1)%v = 0.5_wp + 1.0e-9_wp*real(i, wp)
      call affine(w, bias, x1, y1)
      sink = sink + y1(1)%d(1)
    end do
    t1(5) = toc()

    ! --- order 2 ---------------------------------------------------------
    call tic()
    do i = 1, ncall2
      xh(1)%v%v = 0.5_wp + 1.0e-9_wp*real(i, wp)
      call a2_strided(w, bias, xh, yh)
      sink = sink + yh(1)%d(1)%d(1)
    end do
    t2(1) = toc()

    call tic()
    do i = 1, ncall2
      xh(1)%v%v = 0.5_wp + 1.0e-9_wp*real(i, wp)
      call a2_contig(w, bias, xh, yh)
      sink = sink + yh(1)%d(1)%d(1)
    end do
    t2(2) = toc()

    call tic()
    do i = 1, ncall2
      xh(1)%v%v = 0.5_wp + 1.0e-9_wp*real(i, wp)
      call a2_inline(w, bias, xh, yh)
      sink = sink + yh(1)%d(1)%d(1)
    end do
    t2(3) = toc()

    call tic()
    do i = 1, ncall2
      xh(1)%v%v = 0.5_wp + 1.0e-9_wp*real(i, wp)
      call a2_axpy(w, bias, xh, yh)
      sink = sink + yh(1)%d(1)%d(1)
    end do
    t2(4) = toc()

    call tic()
    do i = 1, ncall2
      xh(1)%v%v = 0.5_wp + 1.0e-9_wp*real(i, wp)
      call affine(w, bias, xh, yh)
      sink = sink + yh(1)%d(1)%d(1)
    end do
    t2(5) = toc()

    ! --- floor ------------------------------------------------------------
    call tic()
    do i = 1, ncall1
      xr(1) = 0.5_wp + 1.0e-9_wp*real(i, wp)
      call layer%forward(xr, yr)
      sink = sink + yr(1)
    end do
    t_re = toc()

    ! Keeps every loop above alive under any optimiser.
    if (sink == 1.234e30_wp) write (*, '(a)') 'unreachable'
  end subroutine

  subroutine check1(w, b, x, y, dmax)
    !! Every lane of a first-order result against the reference.
    real(wp), intent(in) :: w(:, :), b(:)
    type(dual1_n8), intent(in) :: x(:), y(:)
    real(wp), intent(inout) :: dmax

    real(wp) :: xl(size(x)), yl(size(y))
    integer :: p

    xl = x%v
    call ref_lane(w, b, xl, yl, .true.)
    dmax = max(dmax, maxval(abs(y%v - yl)))
    do p = 1, NDIR
      xl = x%d(p)
      call ref_lane(w, b, xl, yl, .false.)
      dmax = max(dmax, maxval(abs(y%d(p) - yl)))
    end do
  end subroutine

  subroutine check2(w, b, x, y, dmax)
    !! Every lane of a second-order result against the reference.
    real(wp), intent(in) :: w(:, :), b(:)
    type(dual2_n8), intent(in) :: x(:), y(:)
    real(wp), intent(inout) :: dmax

    real(wp) :: xl(size(x)), yl(size(y))
    integer :: p, q

    xl = x%v%v
    call ref_lane(w, b, xl, yl, .true.)
    dmax = max(dmax, maxval(abs(y%v%v - yl)))
    do p = 1, NDIR
      xl = x%v%d(p)
      call ref_lane(w, b, xl, yl, .false.)
      dmax = max(dmax, maxval(abs(y%v%d(p) - yl)))

      xl = x%d(p)%v
      call ref_lane(w, b, xl, yl, .false.)
      dmax = max(dmax, maxval(abs(y%d(p)%v - yl)))

      do q = 1, NDIR
        xl = x%d(p)%d(q)
        call ref_lane(w, b, xl, yl, .false.)
        dmax = max(dmax, maxval(abs(y%d(p)%d(q) - yl)))
      end do
    end do
  end subroutine

  pure function lane(j, l) result(v)
    integer, intent(in) :: j, l
    real(wp) :: v

    v = 0.5_wp*sin(real(j + 13*l, wp))
  end function

  subroutine tic()
    call system_clock(clock0)
  end subroutine

  function toc() result(secs)
    real(real64) :: secs
    integer(int64) :: c1, rate

    call system_clock(c1, rate)
    secs = real(c1 - clock0, real64)/real(rate, real64)
  end function

end program
