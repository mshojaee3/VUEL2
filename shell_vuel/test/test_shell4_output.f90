module test_shell4_output
  !! Unit tests for src/element/shell4_output.f90: the output schedule, the
  !! element buffer and the CSV rows read back.
  use, intrinsic :: iso_fortran_env, only: real64
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  use testdrive, only: new_unittest, unittest_type, error_type, check, test_failed
  use kinds, only: wp
  use element_shell4_core, only: nIP, nSvarsCore
  use element_shell4_output, only: output_due, output_reached, output_open, output_close, &
                                   output_store, output_write, n_stored, label_out, &
                                   nstatev_out, sv_out
  implicit none
  private
  public :: collect_shell4_output

  !> Written to the directory the tests run in, and deleted afterwards
  character(len=*), parameter :: SCRATCH_FILE = 'test_shell4_output.csv'

contains

  subroutine collect_shell4_output(testsuite)
    type(unittest_type), allocatable, intent(out) :: testsuite(:)

    testsuite = [ &
      new_unittest("schedule", test_schedule), &
      new_unittest("schedule-tolerance", test_schedule_tolerance), &
      new_unittest("store-grows", test_store_grows), &
      new_unittest("roundtrip", test_roundtrip), &
      new_unittest("nan", test_nan) &
      ]
  end subroutine

  ! --- schedule ------------------------------------------------------------

  subroutine test_schedule(error)
    !! Increments of 0.07 in a step of period 1, the last one cut to end at
    !! the period: the output increments are the first at or after 0.25, 0.5,
    !! 0.75 and the step end.
    type(error_type), allocatable, intent(out) :: error
    real(wp), parameter :: PERIOD = 1.0_wp, DT = 0.07_wp
    integer, parameter :: N_INC = 15
    integer :: hits(N_INC), n_hits

    call run_schedule(PERIOD, DT, N_INC, 4, hits, n_hits)
    call check(error, n_hits, 4, "wrong number of output increments")
    if (allocated(error)) return
    call check(error, all(hits(1:4) == [4, 8, 11, 15]), .true., &
               "output at the wrong increments")
    if (allocated(error)) return

    call run_schedule(PERIOD, DT, N_INC, 0, hits, n_hits)
    call check(error, n_hits, 0, "no output increments with n_intervals = 0")
    if (allocated(error)) return

    ! One increment spanning two interval times writes once and counts both.
    call check(error, output_due(0.6_wp, PERIOD, 4, 0), .true., &
               "an increment past two interval times is an output increment")
    if (allocated(error)) return
    call check(error, output_reached(0.6_wp, PERIOD, 4, 0), 2, &
               "k_out must advance past both interval times")
    if (allocated(error)) return
    call check(error, output_reached(0.1_wp, PERIOD, 4, 0), 0, &
               "k_out must not advance before the first interval time")
  end subroutine

  subroutine test_schedule_tolerance(error)
    !! A step time one ulp short of the period reaches the last interval;
    !! three ulps short do not. An earlier interval time is not reached even
    !! one ulp short, as in Abaqus.
    type(error_type), allocatable, intent(out) :: error
    real(wp), parameter :: PERIOD = 100.0_wp
    real(wp) :: t

    t = nearest(PERIOD, -1.0_wp)
    call check(error, output_due(t, PERIOD, 4, 3), .true., &
               "a step time short of the period by rounding must trigger the last interval")
    if (allocated(error)) return
    call check(error, output_reached(t, PERIOD, 4, 3), 4, &
               "the last interval must count as reached")
    if (allocated(error)) return

    t = nearest(nearest(nearest(PERIOD, -1.0_wp), -1.0_wp), -1.0_wp)
    call check(error, output_due(t, PERIOD, 4, 3), .false., &
               "a step time 3 ulps short of the period must not trigger the last interval")
    if (allocated(error)) return

    t = nearest(0.5_wp*PERIOD, -1.0_wp)
    call check(error, output_due(t, PERIOD, 4, 1), .false., &
               "a step time one ulp short of an interval time must not trigger it")
    if (allocated(error)) return
    call check(error, output_due(0.5_wp*PERIOD, PERIOD, 4, 1), .true., &
               "a step time equal to an interval time must trigger it")
  end subroutine

  ! --- buffer ----------------------------------------------------------------

  subroutine test_store_grows(error)
    !! More elements than the initial capacity: all are kept, in order.
    type(error_type), allocatable, intent(out) :: error
    integer, parameter :: N_ELEM = 1000
    real(wp) :: sv(nIP*nSvarsCore)
    character(len=256) :: msg
    logical :: ok
    integer :: e

    call output_open(SCRATCH_FILE, 0, .false., ok, msg)
    call check(error, ok, .true., "output_open failed: "//trim(msg))
    if (allocated(error)) return

    do e = 1, N_ELEM
      sv = real(e, wp)
      call output_store(e, 0, sv)
    end do

    call check(error, n_stored, N_ELEM, "not every element was stored")
    if (.not. allocated(error)) &
      call check(error, all(label_out(1:N_ELEM) == [(e, e = 1, N_ELEM)]), .true., &
                 "labels lost or reordered while growing")
    if (.not. allocated(error)) &
      call check(error, all(nstatev_out(1:N_ELEM) == 0), .true., "nstatev lost while growing")
    if (.not. allocated(error)) then
      do e = 1, N_ELEM
        if (any(sv_out(1:size(sv), e) /= real(e, wp))) then
          call test_failed(error, "values lost or reordered while growing")
          exit
        end if
      end do
    end if

    call output_write(1, 1, 0.0_wp, 0.0_wp)
    call output_close()
    call delete_scratch()
  end subroutine

  ! --- file --------------------------------------------------------------------

  subroutine test_roundtrip(error)
    !! Two output increments of two elements, one with two state variables
    !! per point and one without: the header, every row, and every value
    !! read back exactly.
    type(error_type), allocatable, intent(out) :: error
    integer, parameter :: MAX_NSTATEV = 2, N_COLS = nSvarsCore + MAX_NSTATEV
    integer, parameter :: LABELS(2) = [101, 7], NSTATEV(2) = [2, 0]
    integer, parameter :: KSTEP(2) = [1, 2], KINC(2) = [412, 9]
    real(wp), parameter :: TOTAL(2) = [0.05_wp, 0.13_wp], STEP(2) = [0.05_wp, 0.03_wp]
    real(wp), parameter :: SENTINEL = -999.0_wp
    character(len=*), parameter :: HEADER = &
      'kStep,kInc,total_time,step_time,elem,ip,' // &
      'eps1,eps2,eps3,eps4,eps5,eps6,eps7,eps8,eps9,eps10,eps11,eps12,eps13,' // &
      'sig1,sig2,sig3,sig4,sig5,sig6,sig7,sig8,sig9,sig10,sig11,sig12,sig13,sv1,sv2'
    real(wp), allocatable :: sv(:)
    real(wp) :: vals(N_COLS), expected(N_COLS)
    real(real64) :: tt, st
    character(len=4096) :: row
    character(len=256) :: msg
    logical :: ok
    integer :: u, ios, j, e, ip, nsv, n_rows
    integer :: kstep_r, kinc_r, elem_r, ip_r

    call output_open(SCRATCH_FILE, MAX_NSTATEV, .false., ok, msg)
    call check(error, ok, .true., "output_open failed: "//trim(msg))
    if (allocated(error)) return
    do j = 1, 2
      do e = 1, 2
        nsv = nSvarsCore + NSTATEV(e)
        call fill(sv, j, e, nIP*nsv)
        call output_store(LABELS(e), NSTATEV(e), sv)
      end do
      call output_write(KSTEP(j), KINC(j), TOTAL(j), STEP(j))
    end do
    call output_close()

    open(newunit=u, file=SCRATCH_FILE, status='old', action='read')
    read(u, '(a)') row
    call check(error, trim(row), HEADER, "wrong header row")

    n_rows = 0
    do j = 1, 2
      do e = 1, 2
        nsv = nSvarsCore + NSTATEV(e)
        call fill(sv, j, e, nIP*nsv)
        do ip = 1, nIP
          if (allocated(error)) exit
          read(u, '(a)', iostat=ios) row
          if (ios /= 0) then
            call test_failed(error, "fewer rows than written")
            exit
          end if
          n_rows = n_rows + 1
          vals = SENTINEL
          ! The slash ends the list, so trailing empty fields keep SENTINEL.
          row = trim(row)//'/'
          read(row, *) kstep_r, kinc_r, tt, st, elem_r, ip_r, vals
          expected = SENTINEL
          expected(1:nsv) = sv((ip - 1)*nsv + 1:ip*nsv)

          call check(error, kstep_r == KSTEP(j) .and. kinc_r == KINC(j), .true., &
                     "wrong kStep or kInc in row: "//trim(row))
          if (.not. allocated(error)) &
            call check(error, tt == real(TOTAL(j), real64) .and. st == real(STEP(j), real64), &
                       .true., "times not read back exactly in row: "//trim(row))
          if (.not. allocated(error)) &
            call check(error, elem_r == LABELS(e) .and. ip_r == ip, .true., &
                       "wrong element or point in row: "//trim(row))
          if (.not. allocated(error)) &
            call check(error, all(vals == expected), .true., &
                       "values not read back exactly, or material columns not empty, in row: " &
                       //trim(row))
        end do
      end do
    end do
    if (.not. allocated(error)) then
      read(u, '(a)', iostat=ios) row
      call check(error, is_iostat_end(ios), .true., "more rows than written")
    end if
    close(u, status='delete')
  end subroutine

  subroutine test_nan(error)
    !! A NaN value is written as `NaN`, and only that value.
    type(error_type), allocatable, intent(out) :: error
    real(wp) :: sv(nIP*nSvarsCore)
    character(len=4096) :: row
    character(len=256) :: msg
    logical :: ok
    integer :: u

    sv = 1.0_wp
    sv(2) = ieee_value(sv(2), ieee_quiet_nan)

    call output_open(SCRATCH_FILE, 0, .false., ok, msg)
    call check(error, ok, .true., "output_open failed: "//trim(msg))
    if (allocated(error)) return
    call output_store(1, 0, sv)
    call output_write(1, 1, 0.0_wp, 0.0_wp)
    call output_close()

    open(newunit=u, file=SCRATCH_FILE, status='old')
    read(u, '(a)') row
    read(u, '(a)') row
    close(u, status='delete')
    call check(error, index(row, ',1.0') > 0 .and. index(row, ',NaN,') > 0, .true., &
               "NaN not written as NaN in row: "//trim(row))
    if (allocated(error)) return
    call check(error, index(row, 'NaN') == index(row, 'NaN', back=.true.), .true., &
               "more than one NaN in row: "//trim(row))
  end subroutine

  ! --- helpers ------------------------------------------------------------------

  subroutine run_schedule(period, dt, n_inc, n_intervals, hits, n_hits)
    !! Step through `n_inc` increments of `dt`, the last ending at `period`,
    !! as VEXTERNALDB does, and list the output increments.
    real(wp), intent(in) :: period, dt
    integer, intent(in) :: n_inc, n_intervals
    integer, intent(out) :: hits(:), n_hits
    real(wp) :: t_end
    integer :: inc, k_out

    k_out = 0 ; n_hits = 0
    do inc = 1, n_inc
      t_end = real(inc, wp)*dt
      if (inc == n_inc) t_end = period
      if (output_due(t_end, period, n_intervals, k_out)) then
        n_hits = n_hits + 1
        hits(n_hits) = inc
        k_out = output_reached(t_end, period, n_intervals, k_out)
      end if
    end do
  end subroutine

  subroutine fill(sv, j, e, n)
    !! `n` distinct values with full mantissas for increment `j`, element `e`,
    !! spread over several decades and both signs.
    real(wp), allocatable, intent(out) :: sv(:)
    integer, intent(in) :: j, e, n
    integer :: k

    allocate(sv(n))
    do k = 1, n
      sv(k) = (-1.0_wp)**k * 10.0_wp**(mod(k, 7) - 3) &
              / real(3*k + 7*e + 11*j, wp)
    end do
  end subroutine

  subroutine delete_scratch()
    integer :: u

    open(newunit=u, file=SCRATCH_FILE, status='old')
    close(u, status='delete')
  end subroutine
end module
