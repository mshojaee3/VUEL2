! Stand-ins for the Abaqus utility routines the library calls, so that the
! test executable links outside of Abaqus. These are external subroutines, not
! a module, because that is how the library calls them.

subroutine vgetoutdir(outdir, lout)
  !! Abaqus hands back the job directory here. The tests write their scratch
  !! manifests into test_support's scratch directory, so that is what this
  !! reports -- the registry then reads the same manifest the test wrote.
  use test_support, only: SCRATCH_DIR
  implicit none
  character(len=256), intent(out) :: outdir
  integer, intent(out) :: lout
  outdir = SCRATCH_DIR
  lout = len(SCRATCH_DIR)
end subroutine

subroutine xplb_abqerr(code, msg, intv, realv, charv)
  !! Abaqus' diagnostic channel. Severity -3 (fatal) ends the analysis and
  !! never returns; a stub that returned would let the library walk on past a
  !! `call fatal(...)` into the unallocated state that call was guarding, and
  !! crash somewhere unrelated. So this stub ends the process too -- loudly,
  !! and with a non-zero status.
  !!
  !! No test is expected to reach the fatal path: the manifest logic is
  !! exercised through parse_manifest / slot_lookup, which report failures by
  !! returning ok/msg instead. Hitting this means a test tripped an abort it
  !! did not intend to.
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
