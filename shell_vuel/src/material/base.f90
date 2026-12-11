module material_base
  use kinds, only: wp
  implicit none
  private
  public :: wp, material_t, nsec, IDX_HARD

  !> Generalized strains of the section: membrane 1:3, curvature and transverse
  !> shear of the soft director (4:6, 10:11) and of the hard director (7:9, 12:13)
  integer, parameter :: nsec = 13
  !> The strains of a single director shell inside them: membrane, curvature and shear of the hard director
  integer, parameter :: IDX_HARD(8) = [1, 2, 3, 7, 8, 9, 12, 13]

  type, abstract :: material_t
    integer :: kind = 0
    integer :: slot = 0
    integer :: nstatev = 0 ! svars needed per integration point
    real(wp) :: t = 0.0_wp ! thickness => needed by the wrapper
    real(wp) :: rho = 0.0_wp ! density => for mass + damping
    real(wp) :: gref = 0.0_wp ! representative shear modulus, set by load().
    ! Only feeds the drilling penalty kdrill = DRILL_SCALE*gref*t*A/4, which is a
    ! numerical stabilisation, not part of the constitutive response.
    real(wp) :: rinertia(2) = 0.0_wp ! rotary inertia per area of the soft and
    ! the hard director, set by load(); rho*t is the mass per area
    real(wp) :: c0(nsec, nsec) = 0.0_wp ! initial section stiffness d sig / d eps at
    ! zero strain, set by load(), in the order of the section strains above.
    ! The element's Rayleigh-beta damping multiplies with it.
  contains
    procedure(load_i), deferred :: load
    procedure(response_i), deferred :: response
    procedure(cd_i), deferred :: wave_speed ! for dtimeStable
    procedure :: c0_times => c0_times_dense ! for the Rayleigh-beta damping
  end type

  abstract interface
    subroutine load_i(self, slot, ok, msg)
      !! Assign this instance's compile-time parameters for `slot`. The
      !! concrete type's fypp-generated module owns the actual constants;
      !! this only selects which slot's block to copy from.
      import :: material_t
      class(material_t), intent(inout) :: self
      integer, intent(in) :: slot
      logical, intent(out) :: ok
      character(len=:), allocatable, intent(out) :: msg
    end subroutine

    subroutine response_i(self, eps, sv0, sv1, sig, dtime)
      !! Section law: 13 generalized strains -> 13 resultants.
      !! Designed for the most general model from the start: history models
      !! read sv0 and write sv1. The elastic ones ignore both.
      import :: material_t, wp, nsec
      class(material_t), intent(in) :: self
      real(wp), intent(in) :: eps(nsec), sv0(:), dtime
      real(wp), intent(inout) :: sv1(:)
      real(wp), intent(out) :: sig(nsec)
    end subroutine

    pure function cd_i(self) result(c)
      import :: material_t, wp, nsec
      class(material_t), intent(in) :: self
      real(wp) :: c
    end function
  end interface

contains

  subroutine c0_times_dense(self, x, y)
    !! y = c0 x, for a section stiffness without known zeros. A material whose c0
    !! has them overrides this.
    class(material_t), intent(in) :: self
    real(wp), intent(in) :: x(nsec)
    real(wp), intent(out) :: y(nsec)

    y = matmul(self%c0, x)
  end subroutine
end module
