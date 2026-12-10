module element_shell4_output
  !! State output of the VU1 element (docs/vuel-state-output.md). At output
  !! increments the VUEL stores the svars of each of its elements here, and
  !! VEXTERNALDB writes them at the end of the increment to a CSV file of
  !! this process, one row per integration point.
  !!
  !! Plain module variables: thread mode is refused at the start of the
  !! analysis, so a process has one VEXTERNALDB caller and runs all its
  !! VUEL calls on that same thread.
  use, intrinsic :: iso_fortran_env, only: real64
  use kinds, only: wp
  use abaqus_errors, only: fatal
  use element_shell4_core, only: nIP, nSvarsCore, nEps, nSig
  implicit none
  private
  public :: output_due, output_reached, output_open, output_close, &
            output_store, output_write
  public :: n_intervals, output_now, k_out
  public :: max_nstatev, n_stored, label_out, nstatev_out, sv_out
  protected :: max_nstatev, n_stored, label_out, nstatev_out, sv_out

  !> Elements the buffer holds before it first grows
  integer, parameter :: INITIAL_CAPACITY = 64
  !> 9 significant digits in single precision, 17 in double: enough to read
  !> back the stored value exactly. Times always get 17.
  character(len=*), parameter :: FMT_VAL = merge('(ES24.16E3)', '(ES15.8E2) ', wp == real64)
  character(len=*), parameter :: FMT_TIME = '(ES24.16E3)'
  !> Longest field: a value or time in ES24.16E3
  integer, parameter :: FIELD_LEN = 24

  integer, save :: n_intervals = 0       ! per step; 0 = no state output
  logical, save :: output_now = .false.  ! this increment is an output increment
  integer, save :: k_out = 0             ! output intervals of this step already written
  integer, save :: unit_out = -1         ! open state file, -1 if none (newunit never gives -1)

  integer, save :: max_nstatev = 0       ! material columns of the file
  integer, save :: n_stored = 0          ! elements stored this increment
  integer, allocatable, save :: label_out(:), nstatev_out(:)
  real(wp), allocatable, save :: sv_out(:, :)   ! (nIP*(nSvarsCore + max_nstatev), element)
  character(len=:), allocatable, save :: line   ! one row of the file

contains

  pure logical function output_due(t_end, period, n_intervals, k_out)
    !! Whether the increment that ends at step time `t_end` reaches the next
    !! interval time, as Abaqus/Explicit decides when to write a field-output
    !! frame: at the first increment that ends at or after it.
    real(wp), intent(in) :: t_end, period
    integer, intent(in) :: n_intervals, k_out
    real(wp) :: t_next

    output_due = .false.
    if (n_intervals <= 0 .or. k_out >= n_intervals) return
    t_next = period*real(k_out + 1, wp)/real(n_intervals, wp)
    if (k_out + 1 < n_intervals) then
      ! Abaqus compares without tolerance: it writes no frame for a step
      ! time even one ulp short of the interval time.
      output_due = t_end >= t_next
    else
      ! The last increment ends the step at the period exactly; one ulp
      ! absorbs the rounding of t_end against it.
      output_due = t_end >= t_next - spacing(t_next)
    end if
  end function

  pure integer function output_reached(t_end, period, n_intervals, k_out) result(k)
    !! Number of interval times reached by step time `t_end`, at least
    !! `k_out`. More than one past `k_out` if the increment spans several.
    real(wp), intent(in) :: t_end, period
    integer, intent(in) :: n_intervals, k_out

    k = k_out
    do while (output_due(t_end, period, n_intervals, k))
      k = k + 1
    end do
  end function

  subroutine output_open(path, nstatev_max, restart, ok, msg)
    !! Open the state file at `path` with `nstatev_max` material columns. With
    !! `restart`, an existing non-empty file is appended to; otherwise the
    !! file is replaced and starts with the header row.
    character(len=*), intent(in) :: path
    integer, intent(in) :: nstatev_max
    logical, intent(in) :: restart
    logical, intent(out) :: ok
    character(len=*), intent(out) :: msg
    logical :: exists
    integer :: fsize, ios, pos, i
    character(len=16) :: name

    call output_close()
    ok = .false. ; msg = ''

    max_nstatev = nstatev_max
    n_stored = 0
    if (allocated(sv_out)) deallocate(label_out, nstatev_out, sv_out)
    allocate(label_out(INITIAL_CAPACITY), nstatev_out(INITIAL_CAPACITY), &
             sv_out(nIP*(nSvarsCore + max_nstatev), INITIAL_CAPACITY))
    if (allocated(line)) deallocate(line)
    ! six leading fields and one per value, each with its comma
    allocate(character(len=(6 + nSvarsCore + max_nstatev)*(FIELD_LEN + 1)) :: line)

    exists = .false. ; fsize = 0
    if (restart) inquire(file=path, exist=exists, size=fsize)
    if (exists .and. fsize > 0) then
      open(newunit=unit_out, file=path, status='old', position='append', &
           action='write', recl=len(line), iostat=ios, iomsg=msg)
      if (ios /= 0) then ; unit_out = -1 ; return ; end if
    else
      open(newunit=unit_out, file=path, status='replace', &
           action='write', recl=len(line), iostat=ios, iomsg=msg)
      if (ios /= 0) then ; unit_out = -1 ; return ; end if

      pos = 0
      call put('kStep', pos) ; call put('kInc', pos)
      call put('total_time', pos) ; call put('step_time', pos)
      call put('elem', pos) ; call put('ip', pos)
      do i = 1, nEps
        write(name, '(a,i0)') 'eps', i ; call put(trim(name), pos)
      end do
      do i = 1, nSig
        write(name, '(a,i0)') 'sig', i ; call put(trim(name), pos)
      end do
      do i = 1, max_nstatev
        write(name, '(a,i0)') 'sv', i ; call put(trim(name), pos)
      end do
      write(unit_out, '(a)') line(1:pos)
    end if
    ok = .true.
  end subroutine

  subroutine output_close()
    !! Close the state file, if one is open.
    if (unit_out /= -1) close(unit_out)
    unit_out = -1
  end subroutine

  subroutine output_store(label, nstatev, sv)
    !! Append the svars `sv` of element `label`, whose material has
    !! `nstatev` state variables per integration point.
    integer, intent(in) :: label, nstatev
    real(wp), intent(in) :: sv(:)

    if (.not. allocated(sv_out)) return ! no state file was opened
    if (nstatev > max_nstatev) then
      call fatal('state output: nstatev is larger than the state file has columns for')
      return
    end if
    if (n_stored == size(label_out)) call grow()
    n_stored = n_stored + 1
    label_out(n_stored) = label
    nstatev_out(n_stored) = nstatev
    sv_out(1:size(sv), n_stored) = sv
  end subroutine

  subroutine output_write(kstep, kinc, total_time, step_time)
    !! Write the rows of the elements stored this increment and empty the
    !! buffer.
    integer, intent(in) :: kstep, kinc
    real(wp), intent(in) :: total_time, step_time
    integer :: n, ip, i, k0, nsv, pos

    if (unit_out /= -1) then
      do n = 1, n_stored
        nsv = nSvarsCore + nstatev_out(n)
        do ip = 1, nIP
          pos = 0
          call put_int(kstep, pos) ; call put_int(kinc, pos)
          call put_time(real(total_time, real64), pos)
          call put_time(real(step_time, real64), pos)
          call put_int(label_out(n), pos) ; call put_int(ip, pos)
          k0 = (ip - 1)*nsv
          do i = 1, nsv
            call put_real(sv_out(k0 + i, n), pos)
          end do
          do i = nsv + 1, nSvarsCore + max_nstatev
            call put('', pos)
          end do
          write(unit_out, '(a)') line(1:pos)
        end do
      end do
      ! so a run that stops later keeps the rows written so far
      flush(unit_out)
    end if
    n_stored = 0
  end subroutine

  subroutine grow()
    !! Double the capacity of the buffer, keeping what it holds.
    integer, allocatable :: itmp(:)
    real(wp), allocatable :: rtmp(:, :)
    integer :: cap

    cap = 2*size(label_out)
    allocate(itmp(cap)) ; itmp(1:n_stored) = label_out(1:n_stored)
    call move_alloc(itmp, label_out)
    allocate(itmp(cap)) ; itmp(1:n_stored) = nstatev_out(1:n_stored)
    call move_alloc(itmp, nstatev_out)
    allocate(rtmp(size(sv_out, 1), cap)) ; rtmp(:, 1:n_stored) = sv_out(:, 1:n_stored)
    call move_alloc(rtmp, sv_out)
  end subroutine

  subroutine put(field, pos)
    !! Append `field` to `line(1:pos)`, after a comma unless it is the first.
    character(len=*), intent(in) :: field
    integer, intent(inout) :: pos

    if (pos > 0) then
      line(pos+1:pos+1) = ','
      pos = pos + 1
    end if
    line(pos+1:pos+len(field)) = field
    pos = pos + len(field)
  end subroutine

  subroutine put_int(i, pos)
    integer, intent(in) :: i
    integer, intent(inout) :: pos
    character(len=FIELD_LEN) :: buf

    write(buf, '(i0)') i
    call put(trim(buf), pos)
  end subroutine

  subroutine put_real(x, pos)
    !! Append the value `x` without leading blanks; NaN as `NaN`.
    real(wp), intent(in) :: x
    integer, intent(inout) :: pos
    character(len=FIELD_LEN) :: buf

    ! Not ieee_is_nan: its single-precision version is only in the static
    ! runtime, which then clashes with the DLL runtime Abaqus links against.
    ! /fp:precise keeps this comparison.
    if (x /= x) then
      call put('NaN', pos)
    else
      write(buf, FMT_VAL) x
      call put(trim(adjustl(buf)), pos)
    end if
  end subroutine

  subroutine put_time(t, pos)
    real(real64), intent(in) :: t
    integer, intent(inout) :: pos
    character(len=FIELD_LEN) :: buf

    write(buf, FMT_TIME) t
    call put(trim(adjustl(buf)), pos)
  end subroutine
end module
