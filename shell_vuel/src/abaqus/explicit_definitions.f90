! For information on the current file visit:
! https://bristolcompositesinstitute.github.io/RSE-Guide/abaqus-user-subroutines/explicit-typing-abaqus.html

!DIR$ FREEFORM
module abaqus_explicit_definitions
 ! This module exports a kind parameter `abaqus_real_kind` that defines
 ! the real kind (precision) currently in use by Abaqus.
 ! This allows explicit typing in Fortran user subroutines

!DIR$ NOFREEFORM
!DIR$ FIXEDFORMLINESIZE:132
      ! Abaqus/Explicit. Keep this include statement bare: the Abaqus job
      ! driver text-scans the file passed to user= for it, and stages the
      ! precision-matched vaba_param.inc into the directory it compiles in.
      ! A trailing comment on the include line itself defeats that scan, and
      ! the compile then fails with "Cannot open include file".
      include 'vaba_param.inc'
!DIR$ FREEFORM

  private

  ! Detect and export the Abaqus real kind precision
  parameter(a = 0)
  integer, parameter, public :: abaqus_real_kind = kind(a)

end module abaqus_explicit_definitions

