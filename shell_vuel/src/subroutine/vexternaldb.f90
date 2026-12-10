subroutine vexternaldb(l0p, i_Array, niArray, r_Array, nrArray)
  use kinds, only: wp
  use material_registry, only: materials_init, material_max_nstatev
  use element_shell4_output, only: n_intervals, output_now, k_out, output_due, &
                                   output_reached, output_open, output_close, output_write
  use abaqus_errors, only: fatal, warn
  implicit none

  !> Contents of i_Array
  integer, parameter :: i_int_nTotalNodes = 1, &
                        i_int_nTotalElements = 2, &
                        i_int_kStep = 3, &
                        i_int_kInc = 4, &
                        i_int_iStatus = 5, &
                        i_int_lWriteRestart = 6
  !> Possible values for the l0p argument
  integer, parameter :: j_int_StartAnalysis = 0, &
                        j_int_StartStep = 1, &
                        j_int_SetupIncrement = 2, &
                        j_int_StartIncrement = 3, &
                        j_int_EndIncrement = 4, &
                        j_int_EndStep = 5, &
                        j_int_EndAnalysis = 6
  !> Possible values for i_Array(i_int_iStatus)
  integer, parameter :: j_int_Continue = 0, &
                        j_int_TerminateStep = 1, &
                        j_int_TerminateAnalysis = 2
  !> Contents of r_Array. The step period is passed by 2019, not listed in
  !> the 2016 documentation.
  integer, parameter :: i_flt_TotalTime = 1, &
                        i_flt_StepTime = 2, &
                        i_flt_dTime = 3, &
                        i_flt_StepPeriod = 4

  integer, intent(in) :: l0p, niArray, nrArray
  integer, intent(in) :: i_Array(niArray)
  real(wp), intent(in) :: r_Array(nrArray)

  ! Abaqus utilities: threads in this process, ID of the calling thread
  integer, external :: getnumthreads, get_thread_id

  ! The analysis continues from a restart point, so its state file is
  ! appended to
  logical, save :: restart = .false.
  ! Whether the state file of this process is open, or could not be opened
  logical, save :: file_open = .false., file_failed = .false.
  ! k_out after the output increment under way
  integer, save :: k_next = 0
  real(wp) :: t_end
  logical :: ok
  character(len=512) :: msg

  select case (l0p)
  case (j_int_StartAnalysis)
    ! In thread mode Abaqus calls VEXTERNALDB on every thread, and
    ! materials_init must not run concurrently. With MPI each process
    ! has one thread. Only thread 0 reports: fatal from two threads at
    ! once crashes Abaqus with an access violation.
    if (getnumthreads() > 1) then
      if (get_thread_id() == 0) &
        call fatal('thread mode is not supported, run with mp_mode=mpi')
      return
    end if
    call materials_init() ! single-threaded one per process
    ! A new analysis starts at total time 0
    restart = r_Array(i_flt_TotalTime) > 0.0_wp

  case (j_int_StartStep)
    k_out = 0

  case (j_int_StartIncrement)
    ! dTime is final here, so this is the step time EndIncrement reports
    t_end = r_Array(i_flt_StepTime) + r_Array(i_flt_dTime)
    output_now = .false.
    if (file_failed) return
    if (nrArray >= i_flt_StepPeriod) &
      output_now = output_due(t_end, r_Array(i_flt_StepPeriod), n_intervals, k_out)
    if (.not. output_now) return
    k_next = output_reached(t_end, r_Array(i_flt_StepPeriod), n_intervals, k_out)
    ! Opened at the first output increment, so a process without state
    ! output writes no file
    if (.not. file_open) then
      call output_open(state_path(), material_max_nstatev(), restart, ok, msg)
      if (.not. ok) then
        call warn('no state output, cannot open the state file: '//trim(msg))
        file_failed = .true.
        output_now = .false.
        return
      end if
      file_open = .true.
    end if

  case (j_int_EndIncrement)
    if (.not. output_now) return
    call output_write(i_Array(i_int_kStep), i_Array(i_int_kInc), &
                      r_Array(i_flt_TotalTime), r_Array(i_flt_StepTime))
    k_out = k_next
    output_now = .false.

  case (j_int_EndAnalysis)
    call output_close()
    file_open = .false.
  end select

contains

  function state_path() result(path)
    !! <job directory>/<job>_state_r<rank>.csv
    character(len=:), allocatable :: path
    character(len=256) :: outdir, jobname
    character(len=16) :: rank_str
    integer :: lenoutdir, lenjobname, rank

    call vgetoutdir(outdir, lenoutdir)
    call vgetjobname(jobname, lenjobname)
    call vgetrank(rank)
    write(rank_str, '(i0)') rank
    path = outdir(1:lenoutdir)//'/'//jobname(1:lenjobname)//'_state_r'//trim(rank_str)//'.csv'
  end function
end subroutine
