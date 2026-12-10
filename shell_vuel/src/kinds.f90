module kinds
  !! Single source of truth for the floating point precision used throughout
  !! the project.
  !!
  !! Everything that declares a `real` gets its kind from here, as
  !!
  !!     use kinds, only: wp
  !!
  !! rather than aliasing `abaqus_real_kind` itself. This module is the only
  !! place that knows where the precision comes from, so switching Abaqus
  !! between single and double precision -- or building the library against a
  !! host kind for testing -- is a one-line change in one file.
  use abaqus_explicit_definitions, only: abaqus_real_kind
  implicit none
  private
  public :: wp

  integer, parameter :: wp = abaqus_real_kind
    !! Working precision. Matches the precision Abaqus/Explicit was built for,
    !! which is what the solver passes across the user-subroutine interface.
end module kinds
