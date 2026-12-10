module test_material_registry
  !! Unit tests for the material library in src/material/registry.f90.
  !!
  !! Parameters are baked in at build time by fypp from
  !! fypp_codegen/default_materials.json (via tools/fypp_preprocess.py, run
  !! before `fpm test` -- the justfile's test recipe pins that manifest from
  !! any invocation directory, so these values hold). There is no more
  !! manifest file to write or parse at runtime, so these tests exercise
  !! `make`/`load`/`slot_lookup` directly, and check `materials_init`/
  !! `material_get` against the actual compiled-in values.
  use testdrive, only: new_unittest, unittest_type, error_type, check, test_failed
  use material_base, only: wp, material_t
  use material_linear, only: linear_shell_t
  use material_pann_nd_gl_eps_to_nd_pot, only: pann_nd_gl_eps_to_nd_pot_shell_t
  use material_registry, only: slot_t, slot_lookup, &
                               materials_init, material_get, material_max_nstatev, MAT_LINEAR, &
                               MAT_PANN_ND_GL_EPS
  implicit none
  private
  public :: collect_material_registry

  ! The slots fypp_codegen/default_materials.json compiles in: 1 is linear
  ! (-> default_shell_linear.json), 2 is PANN (-> default_shell_pann/). If
  ! those files' values change, update these too -- this is deliberately a
  ! regression check against the default configuration, not an arbitrary
  ! test fixture.
  real(wp), parameter :: EMOD_1 = 2.0685e7_wp, T_1 = 0.03_wp
  real(wp), parameter :: T_2 = 0.05_wp

contains

  subroutine collect_material_registry(testsuite)
    type(unittest_type), allocatable, intent(out) :: testsuite(:)

    testsuite = [ &
      new_unittest("lookup-returns-shared-entry", test_lookup_shared_entry), &
      new_unittest("lookup-out-of-range", test_lookup_out_of_range), &
      new_unittest("lookup-empty-slot", test_lookup_empty_slot), &
      new_unittest("init-and-get", test_init_and_get) &
      ]
  end subroutine

  ! --- slot_lookup --------------------------------------------------------

  subroutine test_lookup_shared_entry(error)
    !! Lookup hands out a pointer to the library entry, not a copy: two
    !! lookups of one slot must reach the same object.
    type(error_type), allocatable, intent(out) :: error
    type(slot_t), allocatable, target :: slots(:)
    class(material_t), pointer :: p1, p2
    character(len=256) :: msg
    logical :: ok

    call build_slots(slots, error)
    if (allocated(error)) return

    call slot_lookup(slots, 1, p1, ok, msg)
    call check(error, ok, .true., "slot 1 lookup failed: "//trim(msg))
    if (allocated(error)) return
    call check(error, associated(p1), .true., "lookup returned a null pointer")
    if (allocated(error)) return

    call slot_lookup(slots, 1, p2, ok, msg)
    call check(error, associated(p1, p2), .true., &
               "two lookups of one slot must reach the same material")
    if (allocated(error)) return

    call check_entry(error, p1)
  end subroutine

  subroutine test_lookup_out_of_range(error)
    !! Both ends of the range, since the library is indexed directly.
    type(error_type), allocatable, intent(out) :: error
    type(slot_t), allocatable, target :: slots(:)
    class(material_t), pointer :: p
    character(len=256) :: msg
    logical :: ok

    call build_slots(slots, error)
    if (allocated(error)) return

    call slot_lookup(slots, 0, p, ok, msg)
    call check(error, ok, .false., "slot 0 must be rejected")
    if (allocated(error)) return
    call check(error, associated(p), .false., "a rejected lookup must return null")
    if (allocated(error)) return
    call check(error, index(msg, 'out of range') > 0, .true., &
               "message should say out of range, got: "//trim(msg))
    if (allocated(error)) return

    call slot_lookup(slots, size(slots) + 1, p, ok, msg)
    call check(error, ok, .false., "a slot past the end must be rejected")
    if (allocated(error)) return
    call check(error, index(msg, 'out of range') > 0, .true., &
               "message should say out of range, got: "//trim(msg))
  end subroutine

  subroutine test_lookup_empty_slot(error)
    !! In range but never filled -- a different mistake from an out-of-range
    !! slot, and worth a different message. `build_slots` deliberately sizes
    !! the array to 2 and only fills slot 1, so slot 2 stays unallocated.
    type(error_type), allocatable, intent(out) :: error
    type(slot_t), allocatable, target :: slots(:)
    class(material_t), pointer :: p
    character(len=256) :: msg
    logical :: ok

    call build_slots(slots, error)
    if (allocated(error)) return

    call slot_lookup(slots, 2, p, ok, msg)
    call check(error, ok, .false., "an unfilled slot must be rejected")
    if (allocated(error)) return
    call check(error, associated(p), .false., "a rejected lookup must return null")
    if (allocated(error)) return
    call check(error, index(msg, 'is empty') > 0, .true., &
               "message should say the slot is empty, got: "//trim(msg))
  end subroutine

  ! --- materials_init / material_get --------------------------------------

  subroutine test_init_and_get(error)
    !! The path vexternaldb and shell4 actually take: initialise once, then
    !! resolve slots by number -- both kinds the default manifest holds. No file I/O is involved any more, so unlike
    !! the old parse_manifest-driven test this needs no scratch directory.
    !!
    !! `ready` is a module-level save with no reset, so this is the only test
    !! that may call materials_init -- a second successful init in this
    !! process is impossible by design.
    type(error_type), allocatable, intent(out) :: error
    class(material_t), pointer :: p1, p2, p3

    call materials_init()

    p1 => material_get(1)
    call check_entry(error, p1)
    if (allocated(error)) return

    ! Re-init must be a no-op: the guard is what lets every parallel package
    ! call materials_init on start-up.
    call materials_init()

    p2 => material_get(1)
    call check(error, associated(p1, p2), .true., "re-init must leave the library intact")
    if (allocated(error)) return
    call check_entry(error, p2)
    if (allocated(error)) return

    p3 => material_get(2)
    call check_pann_entry(error, p3)
    if (allocated(error)) return

    call check(error, material_max_nstatev(), max(p1%nstatev, p3%nstatev), &
               "material_max_nstatev must be the largest nstatev of the slots")
  end subroutine

  ! --- helpers -------------------------------------------------------------

  subroutine build_slots(slots, error)
    !! One filled slot (1, linear, the real compiled-in parameters) plus one
    !! deliberately-unallocated slot (2), for the lookup tests above.
    type(slot_t), allocatable, intent(out) :: slots(:)
    type(error_type), allocatable, intent(out) :: error
    character(len=:), allocatable :: msg
    logical :: ok

    allocate(slots(2))
    allocate(linear_shell_t :: slots(1)%p)
    slots(1)%p%kind = MAT_LINEAR
    slots(1)%p%slot = 1
    call slots(1)%p%load(1, ok, msg)
    if (.not. ok) call test_failed(error, "slot 1 failed to load: "//trim(msg))
  end subroutine

  subroutine check_entry(error, m)
    !! A filled slot must hold a linear_shell_t stamped with its own slot
    !! number and loaded with the real compiled-in parameters.
    type(error_type), allocatable, intent(out) :: error
    class(material_t), intent(in) :: m

    call check(error, m%kind, MAT_LINEAR, "material kind was not stamped on the entry")
    if (allocated(error)) return
    call check(error, m%slot, 1, "material slot was not stamped on the entry")
    if (allocated(error)) return

    select type (m)
    type is (linear_shell_t)
      call check(error, m%emod, EMOD_1, "slot did not load the compiled-in emod", &
                 rel=.true., thr=1.0e-12_wp)
      if (allocated(error)) return
      call check(error, m%t, T_1, "slot did not load the compiled-in t", &
                 rel=.true., thr=1.0e-12_wp)
    class default
      call test_failed(error, "kind 1 must produce a linear_shell_t")
    end select
  end subroutine

  subroutine check_pann_entry(error, m)
    !! Slot 2 must hold a pann_nd_gl_eps_to_nd_pot_shell_t stamped with its
    !! own slot number and loaded with the compiled-in model.
    type(error_type), allocatable, intent(out) :: error
    class(material_t), intent(in) :: m

    call check(error, m%kind, MAT_PANN_ND_GL_EPS, "material kind was not stamped on the entry")
    if (allocated(error)) return
    call check(error, m%slot, 2, "material slot was not stamped on the entry")
    if (allocated(error)) return

    select type (m)
    type is (pann_nd_gl_eps_to_nd_pot_shell_t)
      call check(error, m%t, T_2, "slot did not load the compiled-in t", &
                 rel=.true., thr=1.0e-12_wp)
      if (allocated(error)) return
      call check(error, m%net%n_in(), 8, "slot did not build the compiled-in net")
    class default
      call test_failed(error, "kind 2 must produce a pann_nd_gl_eps_to_nd_pot_shell_t")
    end select
  end subroutine
end module
