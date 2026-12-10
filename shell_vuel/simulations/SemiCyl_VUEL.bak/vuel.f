      SUBROUTINE VUEL(nblock,rhs,amass,dtimeStable,svars,nsvars,
     1                energy,
     2                nnode,ndofel,props,nprops,jprops,njprops,
     3                coords,mcrd,u,du,v,a,
     4                jtype,jElem,
     5                time,period,dtimeCur,dtimePrev,kstep,kinc,
     6                lflags,
     7                dMassScaleFactor,
     8                predef,npredef,
     9                jdltyp,adlmag)
C
C=======================================================================
C  ELEMENT-INDEPENDENT COROTATIONAL (EICR) WRAPPER
C
C  The element BODY (membrane + bending + reduced shear + drilling) is
C  reused verbatim inside subroutine CORELEM.  The wrapper:
C     (1) FILTER  : build reference and current orthonormal frames from
C                   the nodal geometry, extract the element rigid
C                   rotation, and form the small DEFORMATIONAL local DOFs.
C     (2) CORE    : call CORELEM with the deformational DOFs.
C     (3) TRANSFORM: rotate the local force/moment back to global.
C
C  Global assembly is unchanged: rhs holds global nodal forces/moments,
C  exactly as before.  The .inp, DOF layout and load definition are the
C  same.  Rigid-body exact by construction (rigid motion -> zero
C  deformational DOF -> zero force).
C=======================================================================
C
      include 'vaba_param.inc'

      parameter ( jMassCalc            = 1,
     *            jIntForceAndDtStable = 2,
     *            jExternForce         = 3 )
      parameter ( iOpCode = 3, nFlags = 3 )
      parameter ( iElIe = 3, nElEnergy = 12 )
      parameter ( zero=0.d0, one=1.d0, two=2.d0, half=0.5d0,
     *            four=4.d0, safety=0.10d0 )

      integer kblock, i, j, aNode
      integer iu, iv, iw, irx, iry, irz

      double precision t, emod, nu, rho, kappaS, drillScale, G, gnlCore
      double precision area, charL, cwave
      double precision massTot, massNode, IrotNode, IdrillNode
      double precision IrotPhys, IrotFict, alphaRot

      double precision Xg(3,4), xcr(3,4), Xcen(3), xcc(3)
      double precision G1(3), G2(3), E1(3), E2(3), E3(3)
      double precision g1c(3), g2c(3), t1(3), t2(3), t3(3)
      double precision t1n(3), t2n(3), Qe(3,3), thE(3)
      double precision dNxi(4), dNeta(4), xl(4), yl(4)
      double precision Jr11, Jr12, Jr21, Jr22, detJr
      double precision iJr11, iJr12, iJr21, iJr22
      double precision dNdXl(4), dNdYl(4), Hd(2,2), dpsi, cps, sps
      double precision xb, yb, zb, thg(3)
      double precision ue(24), fl(24), eIE
      double precision fLx, fLy, fLz, mLx, mLy, mLz
      double precision Fsx, Fsy, Fsz, Msx, Msy, Msz
      double precision rx, ry, rz, fx, fy, fz
      double precision dampA, betaR, eIEd
      double precision ve(24), fld(24), vcc(3)
      logical bad

      dimension rhs(nblock,ndofel), amass(nblock,ndofel,ndofel),
     *          dtimeStable(nblock),
     *          svars(nblock,nsvars), energy(nblock,nElEnergy),
     *          props(nprops), jprops(njprops),
     *          jElem(nblock), time(2), lflags(nFlags),
     *          coords(nblock,nnode,mcrd),
     *          u(nblock,ndofel), du(nblock,ndofel),
     *          v(nblock,ndofel), a(nblock,ndofel),
     *          dMassScaleFactor(nblock),
     *          predef(nblock,nnode,npredef,2),
     *          adlmag(nblock)

C=======================================================================
C  USER-DEFINED CONSTANT PROPERTIES
C
C  These values are internal to the VUEL.
C  They do NOT come from MATLAB or the Abaqus input file.
C=======================================================================

C     Material and section data come from the SINGLE source SHELLPROP.
C     They are defined in ONE place only (see subroutine SHELLPROP).
      t          = 3.d-2
      emod       = 2.0685d7
      nu         = 3.d-1
      rho        = 1.d3
      kappaS     = 5.d0/6.d0
      drillScale = 1.d-6

C     Mass-proportional damping coefficient hard-coded in VUEL
      dampA = 2.d0	  
C     Stiffness-proportional (Rayleigh beta) damping.
C     Damps high-frequency ringing (mass-prop. dampA cannot). Keep SMALL:
C     it shrinks the true stable dt by ~betaR*omega_max/2, and the element
C     still reports the undamped estimate. Start 2.d-5; halve if unstable.
      betaR = 2.d-5
C     Green-Lagrange (nonlinear) strain in the corotated core.
C     Set to zero to recover the previous linear-in-corot-frame element.
      gnlCore = one

      if (nnode .ne. 4)  return
      if (ndofel .ne. 24) return
      G = emod/(two*(one+nu))

      dNxi(1)  = -0.25d0
      dNxi(2)  =  0.25d0
      dNxi(3)  =  0.25d0
      dNxi(4)  = -0.25d0
      dNeta(1) = -0.25d0
      dNeta(2) = -0.25d0
      dNeta(3) =  0.25d0
      dNeta(4) =  0.25d0

C=======================================================================
C  MASS  (unchanged)
C=======================================================================
      if (lflags(iOpCode) .eq. jMassCalc) then
         do kblock = 1, nblock
            do i = 1, ndofel
               do j = 1, ndofel
                  amass(kblock,i,j) = zero
               end do
            end do
            do aNode = 1, 4
               Xg(1,aNode) = coords(kblock,aNode,1)
               Xg(2,aNode) = coords(kblock,aNode,2)
               Xg(3,aNode) = coords(kblock,aNode,3)
            end do
C           --- true 3D quadrilateral area from diagonals ---
            fx = Xg(1,3) - Xg(1,1)
            fy = Xg(2,3) - Xg(2,1)
            fz = Xg(3,3) - Xg(3,1)
            rx = Xg(1,4) - Xg(1,2)
            ry = Xg(2,4) - Xg(2,2)
            rz = Xg(3,4) - Xg(3,2)
            area = half * dsqrt(
     *              (fy*rz - fz*ry)**2
     *            + (fz*rx - fx*rz)**2
     *            + (fx*ry - fy*rx)**2 )
            if (area .le. zero) area = one
            massTot  = rho*t*area
            massNode = massTot/four
            IrotPhys = rho*area*t**3/48.d0
            alphaRot = 8.d-1
            IrotFict = alphaRot*rho*area*t*area/48.d0
            IrotNode = IrotPhys + IrotFict
            IdrillNode = IrotNode
            do aNode = 1, 4
               iu  = 6*(aNode-1)+1
               iv  = 6*(aNode-1)+2
               iw  = 6*(aNode-1)+3
               irx = 6*(aNode-1)+4
               iry = 6*(aNode-1)+5
               irz = 6*(aNode-1)+6
               amass(kblock,iu ,iu ) = massNode
               amass(kblock,iv ,iv ) = massNode
               amass(kblock,iw ,iw ) = massNode
               amass(kblock,irx,irx) = IrotNode
               amass(kblock,iry,iry) = IrotNode
               amass(kblock,irz,irz) = IdrillNode
            end do
         end do

C=======================================================================
C  INTERNAL FORCE  (corotational wrapper)
C=======================================================================
      else if (lflags(iOpCode) .eq. jIntForceAndDtStable) then

         do kblock = 1, nblock

            bad = .false.
            do i = 1, ndofel
               rhs(kblock,i) = zero
            end do
            do i = 1, nElEnergy
               energy(kblock,i) = zero
            end do

C           --- reference / current global coordinates ---
            do aNode = 1, 4
               iu = 6*(aNode-1)+1
               iv = 6*(aNode-1)+2
               iw = 6*(aNode-1)+3
               Xg(1,aNode) = coords(kblock,aNode,1)
               Xg(2,aNode) = coords(kblock,aNode,2)
               Xg(3,aNode) = coords(kblock,aNode,3)
               xcr(1,aNode) = Xg(1,aNode) + u(kblock,iu)
               xcr(2,aNode) = Xg(2,aNode) + u(kblock,iv)
               xcr(3,aNode) = Xg(3,aNode) + u(kblock,iw)
            end do
            do i = 1, 3
               Xcen(i) = 0.25d0*(Xg(i,1)+Xg(i,2)+Xg(i,3)+Xg(i,4))
               xcc(i) = 0.25d0*(xcr(i,1)+xcr(i,2)+xcr(i,3)+xcr(i,4))
            end do

C           --- reference frame ---
            do i = 1, 3
               G1(i) = zero
               G2(i) = zero
               do aNode = 1, 4
                  G1(i) = G1(i) + dNxi(aNode) *Xg(i,aNode)
                  G2(i) = G2(i) + dNeta(aNode)*Xg(i,aNode)
               end do
            end do
            call corot_cross(G1,G2,E3)
            call corot_unit(E3,bad)
            call corot_unit3(G1,E1,bad)
            call corot_cross(E3,E1,E2)
            call corot_unit(E2,bad)
            if (bad) goto 800

C           --- current frame (t3 = current normal) ---
            do i = 1, 3
               g1c(i) = zero
               g2c(i) = zero
               do aNode = 1, 4
                  g1c(i) = g1c(i) + dNxi(aNode) *xcr(i,aNode)
                  g2c(i) = g2c(i) + dNeta(aNode)*xcr(i,aNode)
               end do
            end do
            call corot_cross(g1c,g2c,t3)
            call corot_unit(t3,bad)
            call corot_unit3(g1c,t1,bad)
            call corot_cross(t3,t1,t2)
            call corot_unit(t2,bad)
            if (bad) goto 800

C           --- local reference coordinates ---
            do aNode = 1, 4
               xl(aNode) = (Xg(1,aNode)-Xcen(1))*E1(1)
     *                   + (Xg(2,aNode)-Xcen(2))*E1(2)
     *                   + (Xg(3,aNode)-Xcen(3))*E1(3)
               yl(aNode) = (Xg(1,aNode)-Xcen(1))*E2(1)
     *                   + (Xg(2,aNode)-Xcen(2))*E2(2)
     *                   + (Xg(3,aNode)-Xcen(3))*E2(3)
            end do

C           --- reference Jacobian, dN/d(local) at centre ---
            Jr11=zero
            Jr12=zero
            Jr21=zero
            Jr22=zero
            do aNode = 1, 4
               Jr11 = Jr11 + dNxi(aNode) *xl(aNode)
               Jr12 = Jr12 + dNxi(aNode) *yl(aNode)
               Jr21 = Jr21 + dNeta(aNode)*xl(aNode)
               Jr22 = Jr22 + dNeta(aNode)*yl(aNode)
            end do
            detJr = Jr11*Jr22 - Jr12*Jr21
            if (detJr .le. zero) then
               bad = .true.
               goto 800
            endif
            iJr11 =  Jr22/detJr
            iJr12 = -Jr12/detJr
            iJr21 = -Jr21/detJr
            iJr22 =  Jr11/detJr
            do aNode = 1, 4
               dNdXl(aNode) = iJr11*dNxi(aNode) + iJr12*dNeta(aNode)
               dNdYl(aNode) = iJr21*dNxi(aNode) + iJr22*dNeta(aNode)
            end do

C           --- S4R orientation update (symmetrise in-plane frame) ---
            do i = 1, 2
               do j = 1, 2
                  Hd(i,j) = zero
               end do
            end do
            do aNode = 1, 4
               xb = (xcr(1,aNode)-xcc(1))*t1(1)
     *            + (xcr(2,aNode)-xcc(2))*t1(2)
     *            + (xcr(3,aNode)-xcc(3))*t1(3)
               yb = (xcr(1,aNode)-xcc(1))*t2(1)
     *            + (xcr(2,aNode)-xcc(2))*t2(2)
     *            + (xcr(3,aNode)-xcc(3))*t2(3)
               Hd(1,1) = Hd(1,1) + xb*dNdXl(aNode)
               Hd(1,2) = Hd(1,2) + xb*dNdYl(aNode)
               Hd(2,1) = Hd(2,1) + yb*dNdXl(aNode)
               Hd(2,2) = Hd(2,2) + yb*dNdYl(aNode)
            end do
            dpsi = datan2( Hd(1,2)-Hd(2,1), Hd(1,1)+Hd(2,2) )
            cps = dcos(dpsi)
            sps = dsin(dpsi)
            do i = 1, 3
               t1n(i) = cps*t1(i) - sps*t2(i)
               t2n(i) = sps*t1(i) + cps*t2(i)
            end do
            do i = 1, 3
               t1(i) = t1n(i)
               t2(i) = t2n(i)
            end do

C           --- element rigid-rotation vector ---
            do i = 1, 3
               do j = 1, 3
                  Qe(i,j) = t1(i)*E1(j) + t2(i)*E2(j) + t3(i)*E3(j)
               end do
            end do
            call corot_logvec(Qe, thE)

C           --- deformational local DOFs ue(24) ---
            do aNode = 1, 4
               iu  = 6*(aNode-1)+1
               iv  = 6*(aNode-1)+2
               iw  = 6*(aNode-1)+3
               irx = 6*(aNode-1)+4
               iry = 6*(aNode-1)+5
               irz = 6*(aNode-1)+6

               xb = (xcr(1,aNode)-xcc(1))*t1(1)
     *            + (xcr(2,aNode)-xcc(2))*t1(2)
     *            + (xcr(3,aNode)-xcc(3))*t1(3)
               yb = (xcr(1,aNode)-xcc(1))*t2(1)
     *            + (xcr(2,aNode)-xcc(2))*t2(2)
     *            + (xcr(3,aNode)-xcc(3))*t2(3)
               zb = (xcr(1,aNode)-xcc(1))*t3(1)
     *            + (xcr(2,aNode)-xcc(2))*t3(2)
     *            + (xcr(3,aNode)-xcc(3))*t3(3)

               ue(iu) = xb - xl(aNode)
               ue(iv) = yb - yl(aNode)
               ue(iw) = zb

               thg(1) = u(kblock,irx) - thE(1)
               thg(2) = u(kblock,iry) - thE(2)
               thg(3) = u(kblock,irz) - thE(3)
               ue(irx) = t1(1)*thg(1)+t1(2)*thg(2)+t1(3)*thg(3)
               ue(iry) = t2(1)*thg(1)+t2(2)*thg(2)+t2(3)*thg(3)
               ue(irz) = t3(1)*thg(1)+t3(2)*thg(2)+t3(3)*thg(3)
            end do

C           --- CORE: your element body, verbatim, on deformational DOFs ---
            call corelem(xl,yl,ue,t,emod,nu,drillScale,gnlCore,
     *                   fl,eIE,bad)
            if (bad) goto 800

C           --- stiffness-proportional (Rayleigh beta) damping ----------
C           local damping force = betaR * K * ve, with ve = frame-projected
C           nodal velocities.  Reuses corelem with gnlCore=0 (pure K*ve) and
C           no state variables are formed or stored between increments.
C           Added to fl BEFORE the transform/projection so the
C           damping force is treated identically to the elastic force.
            if (betaR .gt. zero) then
               vcc(1) = zero
               vcc(2) = zero
               vcc(3) = zero
               do aNode = 1, 4
                  iu = 6*(aNode-1)+1
                  vcc(1) = vcc(1) + v(kblock,iu)
                  vcc(2) = vcc(2) + v(kblock,iu+1)
                  vcc(3) = vcc(3) + v(kblock,iu+2)
               end do
               vcc(1) = 0.25d0*vcc(1)
               vcc(2) = 0.25d0*vcc(2)
               vcc(3) = 0.25d0*vcc(3)
               do aNode = 1, 4
                  iu  = 6*(aNode-1)+1
                  iv  = 6*(aNode-1)+2
                  iw  = 6*(aNode-1)+3
                  irx = 6*(aNode-1)+4
                  iry = 6*(aNode-1)+5
                  irz = 6*(aNode-1)+6
                  fx = v(kblock,iu) - vcc(1)
                  fy = v(kblock,iv) - vcc(2)
                  fz = v(kblock,iw) - vcc(3)
                  ve(iu) = fx*t1(1)+fy*t1(2)+fz*t1(3)
                  ve(iv) = fx*t2(1)+fy*t2(2)+fz*t2(3)
                  ve(iw) = fx*t3(1)+fy*t3(2)+fz*t3(3)
                  rx = v(kblock,irx)
                  ry = v(kblock,iry)
                  rz = v(kblock,irz)
                  ve(irx) = rx*t1(1)+ry*t1(2)+rz*t1(3)
                  ve(iry) = rx*t2(1)+ry*t2(2)+rz*t2(3)
                  ve(irz) = rx*t3(1)+ry*t3(2)+rz*t3(3)
               end do
               call corelem(xl,yl,ve,t,emod,nu,drillScale,
     *                      zero,fld,eIEd,bad)
               if (bad) goto 800
               do i = 1, 24
                  fl(i) = fl(i) + betaR*fld(i)
               end do
            endif

            energy(kblock,iElIe) = eIE

C           --- TRANSFORM local force/moment back to global ---
            do aNode = 1, 4
               iu  = 6*(aNode-1)+1
               iv  = 6*(aNode-1)+2
               iw  = 6*(aNode-1)+3
               irx = 6*(aNode-1)+4
               iry = 6*(aNode-1)+5
               irz = 6*(aNode-1)+6
               fLx = fl(iu)
               fLy = fl(iv)
               fLz = fl(iw)
               mLx = fl(irx)
               mLy = fl(iry)
               mLz = fl(irz)
               rhs(kblock,iu) = fLx*t1(1)+fLy*t2(1)+fLz*t3(1)
               rhs(kblock,iv) = fLx*t1(2)+fLy*t2(2)+fLz*t3(2)
               rhs(kblock,iw) = fLx*t1(3)+fLy*t2(3)+fLz*t3(3)
               rhs(kblock,irx) = mLx*t1(1)+mLy*t2(1)+mLz*t3(1)
               rhs(kblock,iry) = mLx*t1(2)+mLy*t2(2)+mLz*t3(2)
               rhs(kblock,irz) = mLx*t1(3)+mLy*t2(3)+mLz*t3(3)
            end do

C           --- EICR SELF-EQUILIBRIUM PROJECTION --------------------
C           Remove net force, then net moment about the true current
C           centroid xcc.  Corrections lie purely in the rigid
C           translation/rotation modes, so they vanish for an exactly
C           equilibrated force and only strip the spurious resultant
C           Rt*sum(ue x fl) introduced by the plain transform -- the
C           source of the high-load energy growth.
            Fsx = zero
            Fsy = zero
            Fsz = zero
            do aNode = 1, 4
               iu = 6*(aNode-1)+1
               iv = 6*(aNode-1)+2
               iw = 6*(aNode-1)+3
               Fsx = Fsx + rhs(kblock,iu)
               Fsy = Fsy + rhs(kblock,iv)
               Fsz = Fsz + rhs(kblock,iw)
            end do
            Fsx = 0.25d0*Fsx
            Fsy = 0.25d0*Fsy
            Fsz = 0.25d0*Fsz
            do aNode = 1, 4
               iu = 6*(aNode-1)+1
               iv = 6*(aNode-1)+2
               iw = 6*(aNode-1)+3
               rhs(kblock,iu) = rhs(kblock,iu) - Fsx
               rhs(kblock,iv) = rhs(kblock,iv) - Fsy
               rhs(kblock,iw) = rhs(kblock,iw) - Fsz
            end do

            Msx = zero
            Msy = zero
            Msz = zero
            do aNode = 1, 4
               iu  = 6*(aNode-1)+1
               iv  = 6*(aNode-1)+2
               iw  = 6*(aNode-1)+3
               irx = 6*(aNode-1)+4
               iry = 6*(aNode-1)+5
               irz = 6*(aNode-1)+6
               rx = xcr(1,aNode) - xcc(1)
               ry = xcr(2,aNode) - xcc(2)
               rz = xcr(3,aNode) - xcc(3)
               fx = rhs(kblock,iu)
               fy = rhs(kblock,iv)
               fz = rhs(kblock,iw)
               Msx = Msx + (ry*fz - rz*fy) + rhs(kblock,irx)
               Msy = Msy + (rz*fx - rx*fz) + rhs(kblock,iry)
               Msz = Msz + (rx*fy - ry*fx) + rhs(kblock,irz)
            end do
            Msx = 0.25d0*Msx
            Msy = 0.25d0*Msy
            Msz = 0.25d0*Msz
            do aNode = 1, 4
               irx = 6*(aNode-1)+4
               iry = 6*(aNode-1)+5
               irz = 6*(aNode-1)+6
               rhs(kblock,irx) = rhs(kblock,irx) - Msx
               rhs(kblock,iry) = rhs(kblock,iry) - Msy
               rhs(kblock,irz) = rhs(kblock,irz) - Msz
            end do

C           --- mass-proportional damping: rhs += dampA * M * v ---
C           (VUEL gets no automatic bulk viscosity; this replaces it)
            if (dampA .gt. zero) then
               area = half*dabs(
     *            (Xg(1,1)*Xg(2,2)-Xg(2,1)*Xg(1,2))
     *          + (Xg(1,2)*Xg(2,3)-Xg(2,2)*Xg(1,3))
     *          + (Xg(1,3)*Xg(2,4)-Xg(2,3)*Xg(1,4))
     *          + (Xg(1,4)*Xg(2,1)-Xg(2,4)*Xg(1,1)) )
               if (area .le. zero) area = one
               massNode = rho*t*area/four
               IrotPhys = rho*area*t**3/48.d0
               IrotFict = 8.d-1*rho*area*t*area/48.d0
               IrotNode = IrotPhys + IrotFict
               do aNode = 1, 4
                  iu  = 6*(aNode-1)+1
                  iv  = 6*(aNode-1)+2
                  iw  = 6*(aNode-1)+3
                  irx = 6*(aNode-1)+4
                  iry = 6*(aNode-1)+5
                  irz = 6*(aNode-1)+6
                  rhs(kblock,iu) =rhs(kblock,iu) +dampA*massNode*v(kblock,iu)
                  rhs(kblock,iv) =rhs(kblock,iv) +dampA*massNode*v(kblock,iv)
                  rhs(kblock,iw) =rhs(kblock,iw) +dampA*massNode*v(kblock,iw)
                  rhs(kblock,irx)=rhs(kblock,irx)+dampA*IrotNode*v(kblock,irx)
                  rhs(kblock,iry)=rhs(kblock,iry)+dampA*IrotNode*v(kblock,iry)
                  rhs(kblock,irz)=rhs(kblock,irz)+dampA*IrotNode*v(kblock,irz)
               end do
            endif

C           --- true 3D quadrilateral area from diagonals ---
            fx = Xg(1,3) - Xg(1,1)
            fy = Xg(2,3) - Xg(2,1)
            fz = Xg(3,3) - Xg(3,1)
            rx = Xg(1,4) - Xg(1,2)
            ry = Xg(2,4) - Xg(2,2)
            rz = Xg(3,4) - Xg(3,2)
            area = half * dsqrt(
     *              (fy*rz - fz*ry)**2
     *            + (fz*rx - fx*rz)**2
     *            + (fx*ry - fy*rx)**2 )
            if (area .le. zero) area = detJr*four
            charL = dsqrt(area)
            cwave = dsqrt(emod/(rho*(one-nu*nu)))
            dtimeStable(kblock) = safety*charL/cwave
            goto 900

  800       continue
            do i = 1, ndofel
               rhs(kblock,i) = zero
            end do
            do i = 1, nElEnergy
               energy(kblock,i) = zero
            end do
            dtimeStable(kblock) = zero
  900       continue

         end do

C=======================================================================
C  EXTERNAL FORCE
C=======================================================================
      else if (lflags(iOpCode) .eq. jExternForce) then
         do kblock = 1, nblock
            do i = 1, ndofel
               rhs(kblock,i) = zero
            end do
         end do
      endif

      return
      end


C=======================================================================
C  CORE ELEMENT  -- this is your plate_vu2.f body, UNCHANGED except:
C     u(kblock,XXX)  ->  ue(XXX)        (deformational local DOFs)
C     x(i),y(i)      ->  xl(i),yl(i)    (local reference coords)
C     energy(.,iElIe)->  eIE            (returned)
C     "badJac"/goto900 -> bad=.true.; return
C  Main call uses gnlCore; damping call uses gnl=0 for K*v.
C=======================================================================
      subroutine corelem(xl,yl,ue,t,emod,nu,drillScale,gnl,
     *                    fint,eIE,bad)
      include 'vaba_param.inc'
      double precision xl(4), yl(4), ue(24)
      double precision t, emod, nu, drillScale, gnl
      double precision fint(24), eIE
      logical bad

      parameter ( zero=0.d0, one=1.d0, two=2.d0, half=0.5d0,
     *            pt=0.5773502691896257d0 )

      integer ig, jg, i, aNode
      integer iu, iv, iw, irx, iry, irz
      double precision G
      double precision xi, eta, wgt, detJ
      double precision J11, J12, J21, J22
      double precision invJ11, invJ12, invJ21, invJ22
      double precision N(4), dNdxi(4), dNdeta(4), dNdx(4), dNdy(4)
      double precision Bdr(24)
      double precision u0x,u0y,v0x,v0y,w0x,w0y
      double precision phix,phiy,phixx,phixy,phiyx,phiyy
      double precision dux,duy
      double precision sedensDr,thetaz,mdrill,kdrill
      double precision e8(8), r8(8)

      bad = .false.
      eIE = zero
      do i = 1, 24
         fint(i) = zero
      end do

      G = emod/(two*(one+nu))


C-----------------------------------------------------------------------
C     Membrane + bending : 2x2 in-plane x 2-pt thickness
C-----------------------------------------------------------------------
      do ig = 1, 2
         if (ig.eq.1) xi = -pt
         if (ig.eq.2) xi =  pt
         do jg = 1, 2
            if (jg.eq.1) eta = -pt
            if (jg.eq.2) eta =  pt
            wgt = one

            N(1) = 0.25d0*(one-xi)*(one-eta)
            N(2) = 0.25d0*(one+xi)*(one-eta)
            N(3) = 0.25d0*(one+xi)*(one+eta)
            N(4) = 0.25d0*(one-xi)*(one+eta)
            dNdxi(1)  = -0.25d0*(one-eta)
            dNdxi(2)  =  0.25d0*(one-eta)
            dNdxi(3)  =  0.25d0*(one+eta)
            dNdxi(4)  = -0.25d0*(one+eta)
            dNdeta(1) = -0.25d0*(one-xi)
            dNdeta(2) = -0.25d0*(one+xi)
            dNdeta(3) =  0.25d0*(one+xi)
            dNdeta(4) =  0.25d0*(one-xi)

            J11=zero
            J12=zero
            J21=zero
            J22=zero
            do i = 1, 4
               J11 = J11 + dNdxi(i) *xl(i)
               J12 = J12 + dNdxi(i) *yl(i)
               J21 = J21 + dNdeta(i)*xl(i)
               J22 = J22 + dNdeta(i)*yl(i)
            end do
            detJ = J11*J22 - J12*J21
            if (detJ .le. zero) then
               bad = .true.
               return
            endif
            invJ11 =  J22/detJ
            invJ12 = -J12/detJ
            invJ21 = -J21/detJ
            invJ22 =  J11/detJ
            do i = 1, 4
               dNdx(i) = invJ11*dNdxi(i) + invJ12*dNdeta(i)
               dNdy(i) = invJ21*dNdxi(i) + invJ22*dNdeta(i)
            end do

            u0x=zero
            u0y=zero
            v0x=zero
            v0y=zero
            w0x=zero
            w0y=zero
            phix=zero
            phiy=zero
            phixx=zero
            phixy=zero
            phiyx=zero
            phiyy=zero
            do aNode = 1, 4
               iu  = 6*(aNode-1)+1
               iv  = 6*(aNode-1)+2
               iw  = 6*(aNode-1)+3
               irx = 6*(aNode-1)+4
               iry = 6*(aNode-1)+5
               u0x = u0x + dNdx(aNode)*ue(iu)
               u0y = u0y + dNdy(aNode)*ue(iu)
               v0x = v0x + dNdx(aNode)*ue(iv)
               v0y = v0y + dNdy(aNode)*ue(iv)
               w0x = w0x + dNdx(aNode)*ue(iw)
               w0y = w0y + dNdy(aNode)*ue(iw)
               phix = phix + N(aNode)*ue(iry)
               phiy = phiy - N(aNode)*ue(irx)
               phixx = phixx + dNdx(aNode)*ue(iry)
               phixy = phixy + dNdy(aNode)*ue(iry)
               phiyx = phiyx - dNdx(aNode)*ue(irx)
               phiyy = phiyy - dNdy(aNode)*ue(irx)
            end do

C           --- Green-Lagrange membrane strain (midsurface) + linear
C               curvature; resultants N,M from SHELLSEC8 ---
            e8(1) = u0x + gnl*half*(u0x*u0x + v0x*v0x + w0x*w0x)
            e8(2) = v0y + gnl*half*(u0y*u0y + v0y*v0y + w0y*w0y)
            e8(3) = (u0y + v0x)
     *            + gnl*(u0x*u0y + v0x*v0y + w0x*w0y)
            e8(4) = phixx
            e8(5) = phiyy
            e8(6) = phixy + phiyx
            e8(7) = zero
            e8(8) = zero

            call shellsec8(e8, r8)

C           --- consistent nonlinear membrane B (u,v,w), linear bending ---
            do aNode = 1, 4
               iu  = 6*(aNode-1)+1
               iv  = 6*(aNode-1)+2
               iw  = 6*(aNode-1)+3
               irx = 6*(aNode-1)+4
               iry = 6*(aNode-1)+5
               dux = dNdx(aNode)
               duy = dNdy(aNode)
               fint(iu) = fint(iu) + detJ*wgt*(
     *              (one+gnl*u0x)*dux*r8(1)
     *            + gnl*u0y*duy*r8(2)
     *            + (gnl*u0y*dux + (one+gnl*u0x)*duy)*r8(3) )
               fint(iv) = fint(iv) + detJ*wgt*(
     *              gnl*v0x*dux*r8(1)
     *            + (one+gnl*v0y)*duy*r8(2)
     *            + ((one+gnl*v0y)*dux + gnl*v0x*duy)*r8(3) )
               fint(iw) = fint(iw) + detJ*wgt*(
     *              gnl*w0x*dux*r8(1)
     *            + gnl*w0y*duy*r8(2)
     *            + (gnl*w0y*dux + gnl*w0x*duy)*r8(3) )
               fint(iry) = fint(iry) + detJ*wgt*(
     *              dux*r8(4) + duy*r8(6) )
               fint(irx) = fint(irx) + detJ*wgt*(
     *              -duy*r8(5) - dux*r8(6) )
            end do
            eIE = eIE + half*( e8(1)*r8(1)+e8(2)*r8(2)+e8(3)*r8(3)
     *                       + e8(4)*r8(4)+e8(5)*r8(5)+e8(6)*r8(6) )
     *                     *detJ*wgt

C           drilling penalty
            do i = 1, 24
               Bdr(i) = zero
            end do
            thetaz = zero
            do aNode = 1, 4
               irz = 6*(aNode-1)+6
               Bdr(irz) = N(aNode)
               thetaz = thetaz + N(aNode)*ue(irz)
            end do
            kdrill = drillScale*G*t
            mdrill = kdrill*thetaz
            do i = 1, 24
               fint(i) = fint(i) + Bdr(i)*mdrill*detJ*wgt
            end do
            sedensDr = half*kdrill*thetaz*thetaz
            eIE = eIE + sedensDr*detJ*wgt

         end do
      end do

C-----------------------------------------------------------------------
C     Transverse shear : 1-pt reduced in plane, 2-pt thickness
C-----------------------------------------------------------------------
      xi  = zero
      eta = zero
      wgt = 4.d0
      N(1)=0.25d0
      N(2)=0.25d0
      N(3)=0.25d0
      N(4)=0.25d0
      dNdxi(1)  = -0.25d0
      dNdxi(2)  =  0.25d0
      dNdxi(3)  =  0.25d0
      dNdxi(4)  = -0.25d0
      dNdeta(1) = -0.25d0
      dNdeta(2) = -0.25d0
      dNdeta(3) =  0.25d0
      dNdeta(4) =  0.25d0
      J11=zero
      J12=zero
      J21=zero
      J22=zero
      do i = 1, 4
         J11 = J11 + dNdxi(i) *xl(i)
         J12 = J12 + dNdxi(i) *yl(i)
         J21 = J21 + dNdeta(i)*xl(i)
         J22 = J22 + dNdeta(i)*yl(i)
      end do
      detJ = J11*J22 - J12*J21
      if (detJ .le. zero) then
         bad = .true.
         return
      endif
      invJ11 =  J22/detJ
      invJ12 = -J12/detJ
      invJ21 = -J21/detJ
      invJ22 =  J11/detJ
      do i = 1, 4
         dNdx(i) = invJ11*dNdxi(i) + invJ12*dNdeta(i)
         dNdy(i) = invJ21*dNdxi(i) + invJ22*dNdeta(i)
      end do

      u0x=zero
      u0y=zero
      v0x=zero
      v0y=zero
      w0x=zero
      w0y=zero
      phix=zero
      phiy=zero
      phixx=zero
      phixy=zero
      phiyx=zero
      phiyy=zero
      do aNode = 1, 4
         iu  = 6*(aNode-1)+1
         iv  = 6*(aNode-1)+2
         iw  = 6*(aNode-1)+3
         irx = 6*(aNode-1)+4
         iry = 6*(aNode-1)+5
         u0x = u0x + dNdx(aNode)*ue(iu)
         u0y = u0y + dNdy(aNode)*ue(iu)
         v0x = v0x + dNdx(aNode)*ue(iv)
         v0y = v0y + dNdy(aNode)*ue(iv)
         w0x = w0x + dNdx(aNode)*ue(iw)
         w0y = w0y + dNdy(aNode)*ue(iw)
         phix = phix + N(aNode)*ue(iry)
         phiy = phiy - N(aNode)*ue(irx)
         phixx = phixx + dNdx(aNode)*ue(iry)
         phixy = phixy + dNdy(aNode)*ue(iry)
         phiyx = phiyx - dNdx(aNode)*ue(irx)
         phiyy = phiyy - dNdy(aNode)*ue(irx)
      end do

C     --- Green-Lagrange transverse shear (midsurface) + consistent B ---
      e8(1) = zero
      e8(2) = zero
      e8(3) = zero
      e8(4) = zero
      e8(5) = zero
      e8(6) = zero
      e8(7) = phix + w0x + gnl*(u0x*phix + v0x*phiy)
      e8(8) = phiy + w0y + gnl*(u0y*phix + v0y*phiy)

      call shellsec8(e8, r8)

      do aNode = 1, 4
         iu  = 6*(aNode-1)+1
         iv  = 6*(aNode-1)+2
         iw  = 6*(aNode-1)+3
         irx = 6*(aNode-1)+4
         iry = 6*(aNode-1)+5
         dux = dNdx(aNode)
         duy = dNdy(aNode)
         fint(iu) = fint(iu) + detJ*wgt*(
     *        gnl*phix*dux*r8(7) + gnl*phix*duy*r8(8) )
         fint(iv) = fint(iv) + detJ*wgt*(
     *        gnl*phiy*dux*r8(7) + gnl*phiy*duy*r8(8) )
         fint(iw) = fint(iw) + detJ*wgt*(
     *        dux*r8(7) + duy*r8(8) )
         fint(iry) = fint(iry) + detJ*wgt*(
     *        N(aNode)*(one+gnl*u0x)*r8(7)
     *      + gnl*u0y*N(aNode)*r8(8) )
         fint(irx) = fint(irx) + detJ*wgt*(
     *        -gnl*v0x*N(aNode)*r8(7)
     *      - N(aNode)*(one+gnl*v0y)*r8(8) )
      end do
      eIE = eIE + half*( e8(7)*r8(7)+e8(8)*r8(8) )*detJ*wgt

      return
      end


C=======================================================================
C  SECTION LAW  :  8 generalized strains  ->  8 stress resultants
C
C  Section constitutive law (LINEAR elastic)
C     in :  e = [ e0xx e0yy g0xy  kxx kyy kxy  gxz gyz ]
C     out:  r = [ Nxx  Nyy  Nxy   Mxx Myy Mxy  Qxz Qyz ]
C
C  Single isotropic layer, symmetric, analytic z-integration:
C     A  = C * t          (membrane)      -> N = A e0
C     D  = C * t^3/12     (bending)        -> M = D kappa
C     As = kappaS * G * t (transverse)     -> Q = As gamma0
C=======================================================================
      subroutine shellsec8(e, r)
      include 'vaba_param.inc'
      double precision e(8), r(8)
      double precision emod, nu, t, kappaS, rho, drillScale
      double precision G, C11, C12, C33, t3
      double precision A11, A12, A66, D11, D12, D66, Ashr
C     Material/section from the SINGLE source SHELLPROP.
      
C     Hard-coded material and section properties
      t      = 3.d-2
      emod   = 2.0685d7
      nu     = 3.d-1
      kappaS = 5.d0/6.d0
	  
      G   = emod/(2.d0*(1.d0+nu))
      C11 = emod/(1.d0-nu*nu)
      C12 = emod*nu/(1.d0-nu*nu)
      C33 = G
      t3  = t*t*t/12.d0
C     section stiffnesses (thickness integration done here)
      A11  = C11*t
      A12  = C12*t
      A66  = C33*t
      D11  = C11*t3
      D12  = C12*t3
      D66  = C33*t3
      Ashr = kappaS*G*t
C     membrane :  N = A e0
      r(1) = A11*e(1) + A12*e(2)
      r(2) = A12*e(1) + A11*e(2)
      r(3) = A66*e(3)
C     bending  :  M = D kappa
      r(4) = D11*e(4) + D12*e(5)
      r(5) = D12*e(4) + D11*e(5)
      r(6) = D66*e(6)
C     transverse shear :  Q = As gamma0
      r(7) = Ashr*e(7)
      r(8) = Ashr*e(8)
      return
      end


C=======================================================================
C  vector helpers
C=======================================================================
      subroutine corot_cross(a,b,c)
      include 'vaba_param.inc'
      double precision a(3), b(3), c(3)
      c(1) = a(2)*b(3) - a(3)*b(2)
      c(2) = a(3)*b(1) - a(1)*b(3)
      c(3) = a(1)*b(2) - a(2)*b(1)
      return
      end

      subroutine corot_unit(a,bad)
      include 'vaba_param.inc'
      double precision a(3), s
      logical bad
      s = dsqrt(a(1)*a(1)+a(2)*a(2)+a(3)*a(3))
      if (s .lt. 1.d-14) then
         bad = .true.
         return
      endif
      a(1) = a(1)/s
      a(2) = a(2)/s
      a(3) = a(3)/s
      return
      end

      subroutine corot_unit3(a,b,bad)
      include 'vaba_param.inc'
      double precision a(3), b(3), s
      logical bad
      s = dsqrt(a(1)*a(1)+a(2)*a(2)+a(3)*a(3))
      if (s .lt. 1.d-14) then
         bad = .true.
         return
      endif
      b(1) = a(1)/s
      b(2) = a(2)/s
      b(3) = a(3)/s
      return
      end

      subroutine corot_logvec(Q, th)
      include 'vaba_param.inc'
      double precision Q(3,3), th(3)
      double precision tr, ct, ang, ax(3), s, fac
      tr = Q(1,1)+Q(2,2)+Q(3,3)
      ct = 0.5d0*(tr-1.d0)
      if (ct .gt.  1.d0) ct =  1.d0
      if (ct .lt. -1.d0) ct = -1.d0
      ang = dacos(ct)
      ax(1) = Q(3,2)-Q(2,3)
      ax(2) = Q(1,3)-Q(3,1)
      ax(3) = Q(2,1)-Q(1,2)
      s = dsqrt(ax(1)*ax(1)+ax(2)*ax(2)+ax(3)*ax(3))
      if (s .lt. 1.d-10) then
         th(1) = 0.5d0*ax(1)
         th(2) = 0.5d0*ax(2)
         th(3) = 0.5d0*ax(3)
      else
         fac = ang/s
         th(1) = fac*ax(1)
         th(2) = fac*ax(2)
         th(3) = fac*ax(3)
      endif
      return
      end
