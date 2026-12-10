module abaqus_errors
  use kinds, only: wp
  implicit none
  private
  public :: fatal, warn

  ! xplb_abqerr severy codes: 1 info, -1 warning, -2 error, -3 fatal.
  integer, parameter :: ABQ_WARNING = -1
  integer, parameter :: ABQ_FATAL = -3

contains

  subroutine fatal(msg)
    !! Report `msg` and request that Abaqus terminate the analysis.
    !!
    !! This does NOT stop execution itself -- xplb_abqerr only terminates
    !! once control returns all the way back to Abaqus, after the current
    !! chain of subroutine calls unwinds. `stop`/`error stop` cannot be used
    !! here to force an immediate halt: with this compiler they pull in a
    !! runtime entry point (`for_stop_core_quiet`) that Abaqus's own bundled
    !! Fortran runtime does not export, which stops the whole subroutine DLL
    !! from loading -- see the writeup in the PR/session that added this
    !! comment for how that was diagnosed.
    !!
    !! Every caller MUST treat this as "something is wrong" and return
    !! immediately afterward, rather than continuing as if it had succeeded
    !! -- in particular, never dereference a pointer/object that a failed
    !! operation left unset.
    character(len=*), intent(in) :: msg
    call emit(ABQ_FATAL, msg)
  end subroutine

  subroutine warn(msg)
    character(len=*), intent(in) :: msg
    call emit(ABQ_WARNING, msg)
  end subroutine
  
  subroutine emit(code, msg)
    integer, intent(in) :: code
    character(len=*), intent(in) :: msg
    integer :: intv(1)
    real(wp) :: realv(1)
    character(8) :: charv(1)

    
    ! The whole message goes in the string argument. The %S substitution
    ! would route through charv, whose entries are fixed at 8 characters --
    ! useless for a filename or a namelist diagnostic.
    intv = 0
    realv = 0.0_wp
    charv = ' '
    call xplb_abqerr(code, 'VUEL: '//trim(msg), intv, realv, charv)
  end subroutine
end module
