program check
  !! test-drive driver for the shell_vuel unit tests.
  !!
  !!   fpm test                                   -- run everything
  !!   fpm test -- material_linear                -- one suite
  !!   fpm test -- material_linear response-general -- one test
  use, intrinsic :: iso_fortran_env, only: error_unit
  use testdrive, only: run_testsuite, new_testsuite, testsuite_type, &
                       select_suite, run_selected, get_argument
  use test_material_linear, only: collect_material_linear
  ! TODO: re-enable PANN -- test_material_pann_nd_gl_eps_to_nd_pot.f90 and
  ! src/material/pann.f90 are disabled together (see registry.fypp), since
  ! pann.f90's load(path, ...) binding no longer matches material_base's
  ! load(slot, ...) interface.
  use test_material_pann_nd_gl_eps_to_nd_pot, only: collect_material_pann_nd_gl_eps_to_nd_pot
  use test_material_registry, only: collect_material_registry
  use test_nn_activation, only: collect_nn_activation
  use test_nn_linear, only: collect_nn_linear
  use test_nn_mlp, only: collect_nn_mlp
  use test_shell4_core, only: collect_shell4_core
  use test_shell4_output, only: collect_shell4_output
  use test_transform, only: collect_transform
  implicit none

  integer :: stat, is
  character(len=:), allocatable :: suite_name, test_name
  type(testsuite_type), allocatable :: testsuites(:)
  character(len=*), parameter :: fmt = '("#", *(1x, a))'

  stat = 0

  testsuites = [ &
    new_testsuite("material_linear", collect_material_linear), &
    new_testsuite("material_pann_nd_gl_eps_to_nd_pot",collect_material_pann_nd_gl_eps_to_nd_pot), &
    new_testsuite("material_registry", collect_material_registry), &
    new_testsuite("nn_activation", collect_nn_activation), &
    new_testsuite("nn_linear", collect_nn_linear), &
    new_testsuite("nn_mlp", collect_nn_mlp), &
    new_testsuite("shell4_core", collect_shell4_core), &
    new_testsuite("shell4_output", collect_shell4_output), &
    new_testsuite("transform", collect_transform) &
    ]

  call get_argument(1, suite_name)
  call get_argument(2, test_name)

  if (allocated(suite_name)) then
    is = select_suite(testsuites, suite_name)
    if (is > 0 .and. is <= size(testsuites)) then
      if (allocated(test_name)) then
        write(error_unit, fmt) "Suite:", testsuites(is)%name
        call run_selected(testsuites(is)%collect, test_name, error_unit, stat)
        if (stat < 0) error stop 1
      else
        write(error_unit, fmt) "Testing:", testsuites(is)%name
        call run_testsuite(testsuites(is)%collect, error_unit, stat)
      end if
    else
      write(error_unit, fmt) "Available testsuites"
      do is = 1, size(testsuites)
        write(error_unit, fmt) "-", testsuites(is)%name
      end do
      error stop 1
    end if
  else
    do is = 1, size(testsuites)
      write(error_unit, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
    end do
  end if

  if (stat > 0) then
    write(error_unit, '(i0, 1x, a)') stat, "test(s) failed!"
    error stop 1
  end if
end program check
