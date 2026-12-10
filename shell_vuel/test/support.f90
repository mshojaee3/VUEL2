module test_support
  !! Where the tests would put the files they write.
  !!
  !! No suite writes files any more -- material parameters are compiled in
  !! by fypp -- but the vgetoutdir stub still needs a job directory to
  !! report, and this is it.
  implicit none
  private
  public :: SCRATCH_DIR

  character(len=*), parameter :: SCRATCH_DIR = 'test-scratch'
    !! Relative to the directory fpm runs the tests from, which is the
    !! project root. The vgetoutdir stub reports this as the job directory.
end module
