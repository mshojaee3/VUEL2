subroutine vuel(nblock,rhs,amass,dtimeStable,svars,nsvars, &
                energy, &
                nnode,ndofel,props,nprops,jprops,njprops, &
                coords,mcrd,u,du,v,a, &
                jtype,jElem, &
                time,period,dtimeCur,dtimePrev,kstep,kinc, &
                lflags, &
                dMassScaleFactor, &
                predef,npredef, &
                jdltyp,adlmag)
  !
  !=======================================================================
  !  Abaqus/Explicit user element: a 4-node total-Lagrangian shell with two directors.
  !
  !  The element has 8 Abaqus nodes: the corner nodes 1:4 carry u and the rotation of the hard
  !  director (dofs 1:6), the companion nodes 5:8 the rotation of the soft one (dofs 1:3).
  !
  !  This routine adapts Abaqus's arrays to the element. Per element it
  !  reads the nodal coordinates, displacements, their increments and the
  !  velocities, calls shell4_force (element_shell4_core) for the global nodal forces and
  !  moments, and stores them in rhs together with the internal energy
  !  and the stable time increment. At state output increments it hands
  !  the svars to element_shell4_output. The mass branch fills the lumped
  !  diagonal of amass.
  !=======================================================================
  !
  use kinds, only: wp
  use material_base, only: material_t
  use material_registry, only: material_get
  use abaqus_errors, only: fatal
  use element_shell4_core, only: shell4_force, shell4_work_t, lumped_nodal_mass, quad_area, &
                           nsvars_required, nsv_per_ip, nIP, kMatSlot, kStateIntervals, CWAVE_SAFETY, DAMP_BETA, &
                           jMassCalc, jIntForceAndDtStable, &
                           iElIe, jExternForce, nFlags, nElEnergy, iOpCode, &
                           nNodes, nDofNode, nDofElem, nDimSpace, nDir, ABQ_DOF
  use element_shell4_output, only: n_intervals, output_now, output_store

  implicit none

  ! Arguments
  ! The element's dofs are gathered from Abaqus's (nblock, ndofel) with ABQ_DOF. That needs
  ! nnode, ndofel and mcrd to match, which is checked first below.
  integer, intent(in) :: nblock, ndofel, nsvars, nprops, njprops, mcrd, &
                         nnode, jtype, kstep, kinc, npredef, jdltyp
  real(wp), intent(in) :: dtimeCur, dtimePrev, period
  real(wp), intent(in) :: props(nprops)
  integer, intent(in) :: jprops(njprops)
  real(wp), intent(in) :: coords(nblock, nnode, nDimSpace)
  real(wp), intent(in) :: u(nblock, ndofel), du(nblock, ndofel), v(nblock, ndofel), a(nblock, ndofel)
  integer, intent(in) :: jElem(nblock)
  real(wp), intent(in) :: adlmag(nblock)
  real(wp), intent(in) :: predef(nblock,nnode,npredef,2)
  integer, intent(in) :: lflags(nFlags)
  real(wp), intent(in) :: dMassScaleFactor(nblock)
  real(wp), intent(in) :: time(2)

  real(wp), intent(out) :: rhs(nblock, ndofel), amass(nblock, ndofel, ndofel), &
                           dtimeStable(nblock), energy(nblock,nElEnergy)
  real(wp), intent(inout) :: svars(nblock,nsvars)

  ! Subroutine-internal variables
  integer :: kblock, i, k, node

  class(material_t), pointer :: mat
  real(wp) :: thick, rho
  real(wp) :: area, char_len, c_wave, e_int
  real(wp) :: m_trans, m_rot(nDir)
  real(wp) :: m_node(nDofNode)

  real(wp) :: x_ref_glob(nDimSpace, nNodes)
  real(wp) :: u_glob(nDofNode, nNodes), du_glob(nDofNode, nNodes), v_glob(nDofNode, nNodes), &
              f_glob(nDofNode, nNodes)
  ! shell4_force's scratch lives here, not in shell4_force: under Abaqus's
  ! default flags every local array is NaN-filled on every call, so here it
  ! is filled once per block instead of once per element (see shell4_work_t)
  type(shell4_work_t) :: work
  logical :: ok
  character(len=32) :: elem_id_str

  if (nnode .ne. 2*nNodes .or. ndofel .ne. nDofElem .or. mcrd .ne. nDimSpace) then
     call fatal('VUEL: the element needs 8 nodes, 36 DOFs and 3 coordinates')
     return
  end if

  !=======================================================================
  !  MATERIAL
  !
  !  jprops(kMatSlot) names a registry slot. The registry was populated
  !  once per process by VEXTERNALDB at j_int_StartAnalysis; everything
  !  read here is read-only for the rest of the analysis.
  !=======================================================================
  if (njprops .lt. kMatSlot) then
    call fatal('VUEL: jprops(1) must give the material slot')
    return ! fatal() only requests termination; jprops(kMatSlot) is unsafe to read
  end if
  mat => material_get(jprops(kMatSlot))
  if (.not. associated(mat)) return ! fatal() already reported why, inside material_get
  thick = mat%t
  rho   = mat%rho
  if (nsvars .lt. nsvars_required(mat)) then
     call fatal('VUEL: VARIABLES= is too small for this material')
     return
  end if

  ! VEXTERNALDB gets no element properties, so the VUEL hands the number
  ! of state output intervals on to it
  if (njprops .ge. kStateIntervals) n_intervals = jprops(kStateIntervals)

  !=======================================================================
  !  MASS
  !=======================================================================
  if (lflags(iOpCode) .eq. jMassCalc) then
     amass = 0.0_wp
     do kblock = 1, nblock
        ! coords is (node, direction), the other way round from the
        ! (component, node) layout of everything else
        do node = 1, nNodes
           x_ref_glob(:, node) = coords(kblock, node, :)
        end do
        area = quad_area(x_ref_glob)
        if (area .le. 0.0_wp) then
           write(elem_id_str, '(i0)') jElem(kblock)
           call fatal('VUEL: element '//trim(elem_id_str)//' has zero area')
           return
        end if
        call lumped_nodal_mass(rho, thick, mat%rinertia, x_ref_glob, area, m_trans, m_rot)
        m_node = [m_trans, m_trans, m_trans, (m_rot(2), i = 1, 3), (m_rot(1), i = 1, 3)]
        do k = 1, nDofElem
           amass(kblock, ABQ_DOF(k), ABQ_DOF(k)) = m_node(mod(k-1, nDofNode) + 1)
        end do
     end do
  
  !=======================================================================
  !  INTERNAL FORCE
  !=======================================================================
  else if (lflags(iOpCode) .eq. jIntForceAndDtStable) then

     ! All elements of a block share one material
     c_wave = mat%wave_speed()

     do kblock = 1, nblock
        ! --- this element's nodal values; coords is (node, direction) ---
        do node = 1, nNodes
           x_ref_glob(:, node) = coords(kblock, node, :)
        end do
        u_glob = reshape(u(kblock, ABQ_DOF), [nDofNode, nNodes])
        du_glob = reshape(du(kblock, ABQ_DOF), [nDofNode, nNodes])
        v_glob = reshape(v(kblock, ABQ_DOF), [nDofNode, nNodes])

        call shell4_force(x_ref_glob, u_glob, du_glob, v_glob, mat, svars(kblock, :), dtimeCur, kinc, DAMP_BETA, &
                          f_glob, e_int, char_len, ok, work)
        if (output_now) call output_store(jElem(kblock), mat%nstatev, &
                                          svars(kblock, 1:nIP*nsv_per_ip(mat)))

        energy(kblock, :) = 0.0_wp
        if (ok) then
           rhs(kblock, ABQ_DOF) = reshape(f_glob, [nDofElem])
           energy(kblock, iElIe) = e_int
           dtimeStable(kblock) = CWAVE_SAFETY*char_len/c_wave
        else
           rhs(kblock, :) = 0.0_wp
           dtimeStable(kblock) = 0.0_wp
        end if
     end do
  
  !=======================================================================
  !  EXTERNAL FORCE
  !=======================================================================
  else if (lflags(iOpCode) .eq. jExternForce) then
     rhs = 0.0_wp
  endif
  
  return
end
  
  
