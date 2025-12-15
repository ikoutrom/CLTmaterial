      subroutine mat_CLT(dmat,etype,SUV1,eps,sig,Del,nst,matfail,
     * hnmat,h1mat)  ! material routine for transversely isotropic material model for CLT wood
      
      use mat_solution_data
      implicit none
        
c      PURPOSE: constitutive model for CLT wood
      
      
c     INPUT ARGUMENTS:  
c     dmat():       a vector containing the material parameters        
c     dmat(1):      Young's modulus for transverse direction 2 = 3     
c     dmat(2):      Young's modulus for longitudinal fiber direction 1
c     dmat(3):      v12 = v13 Poisson ratio
c     dmat(4):      shear modulus G12 = G13
c     dmat(5):      shear modulus G = G23
c     dmat(9):      XC (compressive strength parallel to grain)     
c     dmat(10):     XT (tensile strength parallel to grain)
c     dmat(11):     Sp (shear strength parallel to grain)
c     dmat(12):     YC (compressive strength in isotropy plane)     
c     dmat(13):     YT (tensile strength in isotropy plane)
c     dmat(14):     St (shear strength in isotropy plane)
c     dmat(15):     Np: compressive strength parameter parallel to grain: the initial yield stress in compression is (1-Np)XC
c     dmat(16):     Nt: compressive strength parameter in isotropy plane: the initial yield stress in compression is (1-Nt)YC
c     dmat(17-19):  effective plastic strain parameters e0p, e1p, e2p controlling hardening-softening in compression parallel to grain
c     dmat(20):     residual compressive strength ratio in grain-parallel direction (applicable only if we have softening)
c     dmat(21-23):  effective plastic strain parameters e0t, e1t, e2t controlling hardening-softening in compression for isotropy plane
c     dmat(24):     residual compressive strength ratio in isotropy plane (applicable only if we have softening)
c     dmat(25):     maximum allowable value for grain-parallel damage variable
c     dmat(26):     parameter B controlling grain-parallel damage law
c     dmat(27):     parameter A controlling grain-parallel damage law
c     dmat(29):     maximum allowable value for damage variable in isotropy plane
c     dmat(30):     parameter D controlling damage law in isotropy plane
c     dmat(31):     parameter C controlling damage law in isotropy plane
c     dmat(33-35):  parameters etaP, etaCP and nvP controlling rate-dependency parallel to grain
c     dmat(36-38):  parameters etaT, etaCT and nvT controlling rate-dependency in isotropy plane
c     dmat(39):     reference (characteristic) material length, Lch: if > 0, then we conduct regularization of softening laws based on the ratio of Lch/SUV1(70), where SUV1(70) is element size
c     etype:    integer variable that tells us what type of element has called the routine, 40 = 3D solid, 32 = 2D plane-stress solid, 51 = shell
c     eps:        strain for the new step
c     hnmat:      history variable vector from previous step
c     nst:        integer varliable corresponding to the number of components in sig
c     SUV1:       real matrix containing various important arguments passed from the program flow (e.g., element size etc.)

      
c     OUTPUT ARGUMENTS:
c    Del:	 material stiffness matrix      
c    sig:	  stress for the new step, s_n+1 (this is the value that the routine must return)
c    h1mat:      updated history variable vector for current step
      
      integer etype !character*5 etype
      
      integer nst
      
      real*8 Del(nst,nst), Del0(nst,nst)
      real*8 dmat(100)
      real*8 E, EL, v12, G12, G, v, mDet, v21
      real*8 XC, XT, Sp, YC, YT, St, Np, Nt, cp, ct, dmaxp, Bp
      real*8 Ap, tau0p, dmaxt, Dt, Cdt, tau0t, damp, damt, term1, term2
      real*8 taup, taut, Gv
      real*8 denom1, Xv, fv, dlam, sigF, depsV, sigST(6)
      real*8 epP, e0p, e1p, e2p, rp, epT, e0t, e1t, e2t, rt, dXdep, val1
      real*8 sig(nst), sold(6), eold(6)
      real*8 eps(nst), deps(6), depP(6), dtval, fv1, fv2
      real*8 etaP, etaCP, nvP, etaT, etaCT, nvT, eRp, eRt
      real*8 nvec(6)
      real*8 hnmat(20), h1mat(20)
      integer matfail
      integer i1, i2, idc(6), idir
      logical neg1        ! if true, then we have the "negative" yield criterion which also involves kinematic hardening!
      logical initP, initT        ! if true, then we need to initialize the tau0 values for the damage criteria!
      integer iplast1      ! if > 0, we have plastic flow for a given iteration of the cutting-plane algorithm 
      real*8 SUV1(110)
      
      ! stress update variables
      ! SUV1(1...60):      DO NOT CHANGE THESE!!! These are reserved for storing variables associated with large-deformation solid mechanics!!
      ! SUV1(61):         Porosity
      ! SUV1(62):         rvC
      ! SUV1(63):         Sw
      ! SUV1(64):         Temperature at Gauss point
      ! SUV1(65):         Tetaw (moisture content at Gauss point)
      ! SUV1(66):         y_Pc  (scalar field value at specific Gauss point)
      ! SUV1(67):         Swmid
      ! SUV1(68):         aw
      ! SUV1(69):         w_cr (crack opening displacement)
      ! SUV1(70):         elsiz
      ! SUV1(71):         elCvel = element wavespeed
      ! SUV1(72...100):   currently NOTINUSE, reserved for future variables
      
      ! calculate material wavespeed and store it in SUV1(71) (needed for explicit)
      SUV1(71) = dsqrt(dmat(2)/dmat(98))
      
      
      
      idir = nint(dmat(40))   
      
      if(idir.eq.2) then  ! if the isotropy axis is local axis 2, then reorder the strain components
          idc(1) = 2
          idc(2) = 1
          idc(3) = 3
          idc(4) = 4
          idc(5) = 5
          idc(6) = 6
      
      
      do i1 = 1,6
          Del0(idc(i1),1) = eps(i1)    
      end do !i1
      
      do i1 = 1,6
          eps(i1) = Del0(i1,1)    
      end do !i1
      
      endif
      
      dtval = SUV1(100)
      initP = .false.
      initT = .false.
      E = dmat(1)
      EL = dmat(2)
      v12 = dmat(3)
      G12 = dmat(4)
      G = dmat(5)
      v = (E - 2.d0*G)/(2.d0*G)
      v21 = v12*E/EL
      Del = 0.d0
      mDet = 1.d0-v12*v21-v*v-v12*v21-2.d0*v21*v*v12
      
      XC = dmat(9)
      XT = dmat(10)
      Sp = dmat(11)
      
      YC = dmat(12)
      YT = dmat(13)
      St = dmat(14)
      
      Np = dmat(15)
      Nt = dmat(16)
      
      e0P = dmat(17)
      e1P = dmat(18)
      e2P = dmat(19)
      rP = dmat(20)
      e0T = dmat(21)
      e1T = dmat(22)
      e2T = dmat(23)
      rT = dmat(24)
      
      
      dmaxp = dmat(25)
      Bp = dmat(26)
      Ap = dmat(27)
      
      
      !tau0p = dmat(28)
      
      dmaxt = dmat(29)
      Dt = dmat(30)
      Cdt = dmat(31)
      !tau0t = dmat(32)
      
      if(dmat(39).gt.1.d-10) then     ! if we have defined Lref, then regularize the damage parameters Ap and Cdt, as well as compressive response!
          Ap = Ap*SUV1(70)/dmat(39)
          Cdt = Cdt*SUV1(70)/dmat(39)
          e1P = e1P - e0P
          e1P = e0P + e1P*(dmat(39)/SUV1(70))
          e2P = e2P - e0P
          e2P = e0P + e2P*(dmat(39)/SUV1(70))
          e1T = e1T - e0T
          e1T = e0T + e1T*(dmat(39)/SUV1(70))
          e2T = e2T - e0T
          e2T = e0T + e2T*(dmat(39)/SUV1(70))
      endif
      
      etaP = dmat(33)
      etaCP = dmat(34)
      nvP = dmat(35)
      etaT = dmat(36)
      etaCT = dmat(37)
      nvT = dmat(38)
      
      do i1 = 1,6
          sold(i1) = hnmat(i1) 
          eold(i1) = hnmat(i1+6)
      end do !i1
      
      epP = hnmat(15)
      epT = hnmat(16)
      
      
      tau0p = hnmat(17)
      tau0t = hnmat(18)
      
      deps = 0.d0
      depP = 0.d0
      fv1 = 1.d10     ! give artificially high values to fv1, fv2!!
      fv2 = 1.d10
             if(etype.eq.32) then ! if(etype.eq.'QPSIG') then ! 4Q element, plane stress
              Del(1,1) = EL*(1.d0-v*v)/mDet
              Del(2,2) = E*(1.d0-v21*v12)/mDet
              Del(3,3) = Del(2,2)
              Del(1,2) = (v21+v21*v)*EL/mDet
              Del(1,3) = Del(1,2)
              Del(2,1) = Del(1,2)
              Del(2,3) = (v+v12*v21)*E/mDet
              Del(3,1) = Del(1,3)
              Del(3,2) = Del(2,3)

              if(Del(3,3).gt.1.d-16) then
                  eps(4) = 
     *             -(Del(3,1)*eps(1)+Del(3,2)*eps(2))/Del(3,3)
              endif
              
              
              Del(1,1) = Del(1,1) - Del(1,3)*Del(1,3)/Del(3,3)
              Del(1,2) = Del(1,2) - Del(1,3)*Del(2,3)/Del(3,3)
              Del(1,3) = 0.d0
              Del(2,1) = Del(1,2)
              Del(2,2) = Del(2,2) - Del(2,3)*Del(2,3)/Del(3,3)
              Del(2,3) = 0.d0
              Del(3,1) = 0.d0
              Del(3,2) = 0.d0
              
              Del(3,3) = G12
 
              
              
              
          
             elseif(etype.eq.40) then ! elseif(etype.eq.'SOLID') then !8-node hexahedral element
              deps = eps - eold
              Del(1,1) = EL*(1.d0-v*v)/mDet
              Del(2,2) = E*(1.d0-v21*v12)/mDet
              Del(3,3) = Del(2,2)
              Del(1,2) = (v21+v21*v)*EL/mDet
              Del(1,3) = Del(1,2)
              Del(2,1) = Del(1,2)
              Del(2,3) = (v+v12*v21)*E/mDet
              Del(3,1) = Del(1,3)
              Del(3,2) = Del(2,3)
              Del(4,4) = G12
              Del(5,5) = G
              Del(6,6) = G12
                 
              ! find trial elastic strain
              
              sig = matmul(Del,deps)+sold
              eRp = 0.d0
              eRt = 0.d0
              if((etaP+etaCP).gt.1.d-10) then
                  if(dtval.gt.0.d0) then
                      eRp = dsqrt(deps(1)*deps(1)+deps(4)*deps(4)/2.d0
     *                     +deps(6)*deps(6)/2.d0)/dtval
                  else
                      eRp = 0.d0    
                  endif
                  
                  if(eRp.gt.0.d0) then
                      Sp = Sp + G12*eRp*etaP/(eRp**nvP)
                  endif
                  
                  
              endif
              
              if((etaT+etaCT).gt.1.d-10) then
                  if(dtval.gt.0.d0) then
                      eRt = dsqrt(deps(2)*deps(2)+deps(3)*deps(3)
     *                     +deps(5)*deps(5)/2.d0)/dtval
                  else
                      eRt = 0.d0    
                  endif
                  
                  if(eRt.gt.0.d0) then
                      St = St + G*eRt*etaT/(eRt**nvT)
                  endif
                  
              endif
              
              
              iplast1 = 1 ! initialize to > 0, so that we make at least 1 iteration!
              
              
              DO WHILE (iplast1.gt.0)
              depP = 0.d0
              iplast1 = 0 ! now, set iplast1 to 0. If none of the 2 yield criteria gives plastic flow, then we will exit after the current iteration is complete!
              if(sig(1).ge.0.d0) then
                  Xv = XT
                  neg1 = .false.
                  
                  if(eRp.ne.0.d0) then
                      Xv = Xv + EL*etaP*eRp/(eRp**nvP)
                  endif
                  
                  
              else
                  if(epP.le.e0P) then
                Xv = XC*(1.d0-Np) + XC*Np*(2.d0*epP/e0P-epP*epP/e0P/e0P)
                  elseif(epP.le.e1P) then
                      Xv = XC
                  elseif(epP.le.e2P) then
                      Xv = XC*rp + Xc*(1.d0-rp)*(e2P-ePP)/(e2P-e1P)
                  else
                      Xv = XC*rp
                  endif
                  neg1 = .true.
                  
                  if(eRp.ne.0.d0) then
                      Xv = Xv + EL*etaCP*eRp/(eRp**nvP)
                  endif
                  
              endif
              
              term1 = sig(1)/Xv*sig(1)/Xv
              
              term2 = (sig(4)*sig(4)+sig(6)*sig(6))/Sp/Sp
              
              fv = term1 + term2 - 1.d0
              
              if(fv.gt.fv1.and.fv.gt.1.d-10) then 
                      ! do nothing!!
              elseif(fv.gt.1.d-10) then
                  iplast1 = iplast1 + 1
                  denom1 = 4.d0*Del(1,1)*term1/Xv/Xv
                  denom1 = denom1 + 8.d0*G12*term2/Sp/Sp
                  val1 = 0.d0
                  dXdep = 0.d0
                  if(neg1) then
                      val1 = 2.d0*sig(1)/Xv/Xv*2.d0*sig(1)/Xv/Xv 
                      val1 = val1 + 2.d0*sig(4)/Sp/Sp*4.d0*sig(4)/Sp/Sp
                      val1 = val1 + 2.d0*sig(6)/Sp/Sp*4.d0*sig(6)/Sp/Sp
                      val1 = dsqrt(val1)
                      
                      
                      if(epP.le.e0P) then
                          dXdep = XC*Np*(2.d0/e0P-2.d0*epP/e0P/e0P)
                      elseif(epP.le.e1P) then
                          dXdep = 0.d0
                      elseif(epP.le.e2P) then
                          dXdep = -XC*(1.d0-rp)/(e2P-e1P)
                      else
                          dXdep = 0.d0
                      endif 
                      
                      if(dXdep.ne.0.d0) then
                          dXdep = dXdep*2.d0*1.d0/Xv    ! here we have set term1 = 1.d0, to avoid overshooting for trial elastic state!
                      endif
                  else
                      if(hnmat(17).lt.1.d-32) then
                          initP = .true.
                      endif
                  endif
                  
                  if((dXdep*val1).gt.(-0.5*denom1)) then      ! we add a safeguard, to prevent "denom" from getting too low or even negative!
                      denom1 = denom1 + dXdep*val1
                  endif
                  
                  
                  dlam = fv/denom1
                  
                  if(dlam.ne.dlam) then
                      write(*,*) 'error in matCLT'
                      write(*,*) 'dlam is NaN!'
                      write(*,*) Xv,Sp,XC,dXdep,epP,term2,denom1
                      write(*,*) term1,term2,fv, sig(1)
                  endif
                  
                  
                  
                  depP(1) = dlam*2.d0*sig(1)/Xv/Xv
                  depP(4) = dlam*4.d0*sig(4)/Sp/Sp     ! note that these terms are the plastic strain direction for 2e12 etc!
                  depP(6) = dlam*4.d0*sig(6)/Sp/Sp
                  
                  if(neg1) epP = epP + dlam*val1

              endif
              
              fv1 = fv
              
              
              if(sig(2)+sig(3).ge.0.d0) then
                  Xv = YT
                  neg1 = .false.
                  if(eRt.ne.0.d0) then
                      Xv = Xv + E*etaT*eRt/(eRt**nvT)
                  endif
              else
                  if(epT.le.e0T) then
                Xv = YC*(1.d0-Nt) + YC*Nt*(2.d0*epT/e0T-epT*epT/e0t/e0t)
                  elseif(epT.le.e1t) then
                      Xv = YC
                  elseif(epT.le.e2t) then
                      Xv = YC*rt + Yc*(1.d0-rt)*(e2T-ePt)/(e2T-e1t)
                  else
                      Xv = YC*rt
                  endif
                  neg1 = .true.
                  if(eRt.ne.0.d0) then
                      Xv = Xv + E*etaCT*eRt/(eRt**nvT)
                  endif
              endif
              term1 = (sig(2)+sig(3))/Xv
              term1 = term1*term1
              term2 = (sig(5)*sig(5)-sig(2)*sig(3))/St/St
              fv = term1 + term2 - 1.d0
              
              if(fv.gt.fv2.and.fv.gt.1.d-10) then
                  ! do nothing!
              elseif(fv.gt.1.d-10) then
                  iplast1 = iplast1 + 1
                  nvec(1) = 2.d0*(sig(2)+sig(3))/Xv/Xv - sig(3)/St/St
                  nvec(2) = 2.d0*(sig(2)+sig(3))/Xv/Xv - sig(2)/St/St
                  nvec(3) = 2.d0*sig(5)/St/St
                  denom1 = nvec(1)*(Del(2,2)*nvec(1)+Del(2,3)*nvec(2)) +
     *                     nvec(2)*(Del(3,2)*nvec(1)+Del(3,3)*nvec(2)) +
     *                         2.d0*G*nvec(3)*nvec(3)           
                  
                  val1 = 0.d0
                  dXdep = 0.d0
                  
                  if(neg1) then
                      val1 = nvec(1)*nvec(1) 
     *                 + 2.d0*(nvec(2)*nvec(2)+nvec(3)*nvec(3))
                      val1 = dsqrt(val1)
                      
                      
                      if(epT.le.e0T) then
                          dXdep = YC*Nt*(2.d0/e0T-2.d0*epT/e0T/e0T)
                      elseif(epT.le.e1T) then
                          dXdep = 0.d0
                      elseif(epT.le.e2T) then
                          dXdep = -YC*(1.d0-rt)/(e2T-e1T)
                      else
                          dXdep = 0.d0
                      endif 

                      if(dXdep.ne.0.d0) then
                          dXdep = dXdep*2.d0*1.d0/Xv    ! here we have set term1 = 1.d0, to avoid overshooting for trial elastic state!
                      endif
                  else
                      if(hnmat(18).lt.1.d-32) then
                          initT = .true.
                      endif    
                      
                  endif
                  
                  if((dXdep*val1).gt.(-0.5*denom1)) then      ! we add a safeguard, to prevent "denom" from getting too low or even negative!
                      denom1 = denom1 + dXdep*val1
                  endif
                  
                  dlam = fv/denom1
                  
                  if(dlam.ne.dlam) then
                      write(*,*) 'error in matCLT'
                      write(*,*) 'dlam2 is NaN!'
                      write(*,*) Xv,St,YC,dXdep
                  endif
                  
                  
                  depP(2) = dlam*nvec(1)
                  depP(3) = dlam*nvec(2)
                  depP(5) = dlam*2.d0*nvec(3)     ! note that these terms are the plastic strain direction for 2e23 etc! 
                  
                  if(neg1) epT = epT + dlam*val1
                  
              endif
              
              
              
              if(iplast1.gt.0) sig = sig - matmul(Del,depP)

              
              
              END DO !while
              
              do i1 = 1,6
                  h1mat(i1) = sig(i1) 
                  h1mat(i1+6) = eps(i1)
              end do !i1
              h1mat(15) = epP
              h1mat(16) = epT
              
              ! proceed with damage computation
              
              
              sigST = matmul(Del,eps)
              
              if(hnmat(13).gt.1.d-32.or.initP) then
              taup = sigST(4)*eps(4)+sigST(6)*eps(6)
              if(eps(1).gt.0.d0) taup = taup + sigST(1)*eps(1)
              taup = dsqrt(taup)
              if(taup.le.hnmat(13)) then
                  taup = hnmat(13)    
                  h1mat(13) = hnmat(13)
              else
                  h1mat(13) = taup
              endif
              
              if(initP) tau0P = taup
              
              if(taup.gt.tau0p) then
                  damp = dmaxp/Bp*
     *             ((1.d0+Bp)/(1.d0+Bp*dexp(-Ap*(taup-tau0p)))-1.d0)                  
              else
                  damp = 0.d0
              endif
              
              else
                  h1mat(13) = hnmat(13)
                  damp = 0.d0
              endif
              
              if(hnmat(14).gt.1.d-32.or.initT) then
              taut = sigST(5)*eps(5)
              if(eps(2)+eps(3).gt.0.d0) then
                  taut = taut + sigST(2)*eps(2) + sigST(3)*eps(3)
              endif
              taut = dsqrt(taut)
              if(taut.le.hnmat(14)) then
                  taut = hnmat(14)    
                  h1mat(14) = hnmat(14)
              else
                  h1mat(14) = taut
              endif
              
              if(initT) tau0t = taut
              
              if(taut.gt.tau0t) then
                  damt = dmaxt/Dt*
     *             ((1.d0+Dt)/(1.d0+Dt*dexp(-Cdt*(taut-tau0t)))-1.d0)                  
              else
                  damt = 0.d0
              endif
              
              else
                  h1mat(14) = hnmat(14)
                  damt = 0.d0
              endif
              

              
              h1mat(17) = tau0p
              h1mat(18) = tau0t
              
              damt = dmax1(damp, damt)
              
              sig(1) = sig(1)*(1.d0-damp)
              sig(2) = sig(2)*(1.d0-damt)
              sig(3) = sig(3)*(1.d0-damt)
              sig(4) = sig(4)*(1.d0-damp)
              sig(5) = sig(5)*(1.d0-damt)
              sig(6) = sig(6)*(1.d0-damp)
              
              
              
              ! if the isotropy axis L corresponds to the local axis 2, then reorder the stress and material stiffness components accordingly before rerutning:
              if(idir.eq.2) then  ! if the isotropy axis is local axis 2, then reorder the strain components
                  do i1 = 1,6
                      Del0(i1,1) = sig(idc(i1))    
                  end do !i1
      
                  do i1 = 1,6
                      sig(i1) = Del0(i1,1)    
                  end do !i1

                  Del0 = Del
                  
                  do i1 = 1,6
                      do i2 = 1,6
                          Del(i1,i2) = Del0(idc(i1),idc(i2))        
                      end do !i2
                  end do !i1 
              endif
              
              
              
              
             elseif(etype.eq.51) then ! elseif(etype.eq.'SHELL'.or.etype.eq.'shell') then    ! shell element -NOTE THAT WE PASS THE 6-dimensional arrays, but need to determine the value of eps(3) so that sig(3)=0.d0! 
              deps = eps - eold
              Del(1,1) = EL*(1.d0-v*v)/mDet
              Del(2,2) = E*(1.d0-v21*v12)/mDet
              Del(3,3) = Del(2,2)
              Del(1,2) = (v21+v21*v)*EL/mDet
              Del(1,3) = Del(1,2)
              Del(2,1) = Del(1,2)
              Del(2,3) = (v+v12*v21)*E/mDet
              Del(3,1) = Del(1,3)
              Del(3,2) = Del(2,3)
              Del(4,4) = G12
              Del(5,5) = G
              Del(6,6) = G12
              
              
              ! find eps(3):
              
              if(Del(3,3).gt.1.d-16) then
                  deps(3) = 
     *             -(Del(3,1)*deps(1)+Del(3,2)*deps(2))/Del(3,3)
              endif
              
              
              ! find trial elastic strain
              
              sig = matmul(Del,deps)+sold
              
              
              eRp = 0.d0
              eRt = 0.d0
              if((etaP+etaCP).gt.1.d-10) then
                  if(dtval.gt.0.d0) then
                      eRp = dsqrt(deps(1)*deps(1)+deps(4)*deps(4)/2.d0
     *                     +deps(6)*deps(6)/2.d0)/dtval
                  else
                      eRp = 0.d0    
                  endif
                  
                  if(eRp.gt.0.d0) then
                      Sp = Sp + G12*eRp*etaP/(eRp**nvP)
                  endif
                  
                  
              endif
              
              if((etaT+etaCT).gt.1.d-10) then
                  if(dtval.gt.0.d0) then
                      eRt = dsqrt(deps(2)*deps(2)
     *                     +deps(5)*deps(5)/2.d0)/dtval
                  else
                      eRt = 0.d0    
                  endif
                  
                  if(eRt.gt.0.d0) then
                      St = St + G*eRt*etaT/(eRt**nvT)
                  endif
                  
              endif
              
              
              ! now, reset the "condensed" stiffness matrix of the element:
              
              Del(1,1) = Del(1,1) - Del(1,3)*Del(1,3)/Del(3,3)
              Del(1,2) = Del(1,2) - Del(1,3)*Del(2,3)/Del(3,3)
              Del(1,3) = 0.d0
              Del(2,1) = Del(1,2)
              Del(2,2) = Del(2,2) - Del(2,3)*Del(2,3)/Del(3,3)
              Del(2,3) = 0.d0
              Del(3,1) = 0.d0
              Del(3,2) = 0.d0
              
              Del(3,3) = G12
              Del(4,4) = G
              Del(5,5) = G12                                 
     
              
              
              
              
              iplast1 = 1 ! initialize to > 0, so that we make at least 1 iteration!
              
              
              DO WHILE (iplast1.gt.0)
              depP = 0.d0
              iplast1 = 0 ! now, set iplast1 to 0. If none of the 2 yield criteria gives plastic flow, then we will exit after the current iteration is complete!
              if(sig(1).ge.0.d0) then
                  Xv = XT
                  neg1 = .false.
                  if(eRp.ne.0.d0) then
                      Xv = Xv + EL*etaP*eRp/(eRp**nvP)
                  endif
              else
                  if(epP.le.e0P) then
                Xv = XC*(1.d0-Np) + XC*Np*(2.d0*epP/e0P-epP*epP/e0P/e0P)
                  elseif(epP.le.e1P) then
                      Xv = XC
                  elseif(epP.le.e2P) then
                      Xv = XC*rp + Xc*(1.d0-rp)*(e2P-ePP)/(e2P-e1P)
                  else
                      Xv = XC*rp
                  endif
                  neg1 = .true.
                  if(eRp.ne.0.d0) then
                      Xv = Xv + EL*etaCP*eRp/(eRp**nvP)
                  endif
              endif
              
              term1 = sig(1)/Xv*sig(1)/Xv
              
              term2 = (sig(4)*sig(4)+sig(6)*sig(6))/Sp/Sp
              fv = term1 + term2 - 1.d0
              
              
              if(fv.gt.1.d-10) then
                  iplast1 = iplast1 + 1
                  denom1 = 4.d0*Del(1,1)*term1/Xv/Xv
                  denom1 = denom1 + 8.d0*G12*term2/Sp/Sp
                  val1 = 0.d0
                  dXdep = 0.d0
                  if(neg1) then
                      val1 = 2.d0*sig(1)/Xv/Xv*2.d0*sig(1)/Xv/Xv 
                      val1 = val1 + 2.d0*sig(4)/Sp/Sp*4.d0*sig(4)/Sp/Sp
                      val1 = val1 + 2.d0*sig(6)/Sp/Sp*4.d0*sig(6)/Sp/Sp
                      val1 = dsqrt(val1)
                      
                      
                      if(epP.le.e0P) then
                          dXdep = XC*Np*(2.d0/e0P-2.d0*epP/e0P/e0P)
                      elseif(epP.le.e1P) then
                          dXdep = 0.d0
                      elseif(epP.le.e2P) then
                          dXdep = -XC*(1.d0-rp)/(e2P-e1P)
                      else
                          dXdep = 0.d0
                      endif 
                      
                      if(dXdep.ne.0.d0) then
                          dXdep = dXdep*2.d0*1.d0/Xv    ! here we have set term1 = 1.d0, to avoid overshooting for trial elastic state!
                      endif
                      
                  else
                      if(hnmat(17).lt.1.d-32) then
                          initP = .true.
                      endif 
                  endif
                  
                  if((dXdep*val1).gt.(-0.5*denom1)) then      ! we add a safeguard, to prevent "denom" from getting too low or even negative!
                      denom1 = denom1 + dXdep*val1
                  endif
                  
                  
                  dlam = fv/denom1
                  
                  
                  
                  depP(1) = dlam*2.d0*sig(1)/Xv/Xv
                  depP(4) = dlam*4.d0*sig(4)/Sp/Sp     ! note that these terms are the plastic strain direction for 2e12 etc!
                  depP(6) = dlam*4.d0*sig(6)/Sp/Sp
                  
                  if(neg1) epP = epP + dlam*val1

              endif
              
              
              
              if(sig(2).ge.0.d0) then
                  Xv = YT
                  neg1 = .false.
                  if(eRt.ne.0.d0) then
                      Xv = Xv + E*etaT*eRt/(eRt**nvT)
                  endif
              else
                  if(epT.le.e0T) then
                Xv = YC*(1.d0-Nt) + YC*Nt*(2.d0*epT/e0T-epT*epT/e0t/e0t)
                  elseif(epT.le.e1t) then
                      Xv = YC
                  elseif(epT.le.e2t) then
                      Xv = YC*rt + Yc*(1.d0-rt)*(e2T-ePt)/(e2T-e1t)
                  else
                      Xv = YC*rt
                  endif
                  neg1 = .true.
                  if(eRt.ne.0.d0) then
                      Xv = Xv + E*etaCT*eRt/(eRt**nvT)
                  endif
              endif
              term1 = sig(2)/Xv*sig(2)/Xv
              
              term2 = sig(5)*sig(5)/St/St
              fv = term1 + term2 - 1.d0
              
              
              if(fv.gt.1.d-10) then
                  iplast1 = iplast1 + 1
                  denom1 = 4.d0*Del(2,2)*term1/Xv/Xv
                  denom1 = denom1 + 8.d0*G*term2/St/St
                  val1 = 0.d0
                  dXdep = 0.d0
                  if(neg1) then
                      val1 = 2.d0*sig(2)/Xv/Xv*2.d0*sig(2)/Xv/Xv 
                      val1 = val1 + 2.d0*sig(5)/St/St*4.d0*sig(5)/St/St
                      val1 = dsqrt(val1)
              
                      
                      
                      if(epT.le.e0T) then
                          dXdep = YC*Nt*(2.d0/e0T-2.d0*epT/e0T/e0T)
                      elseif(epT.le.e1T) then
                          dXdep = 0.d0
                      elseif(epT.le.e2T) then
                          dXdep = -YC*(1.d0-rt)/(e2T-e1T)
                      else
                          dXdep = 0.d0
                      endif 

                      if(dXdep.ne.0.d0) then
                          dXdep = dXdep*2.d0*1.d0/Xv    ! here we have set term1 = 1.d0, to avoid overshooting for trial elastic state!
                      endif
                      
                  else
                      if(hnmat(18).lt.1.d-32) then
                          initT = .true.
                      endif  
                  endif
                  
                  if((dXdep*val1).gt.(-0.5*denom1)) then      ! we add a safeguard, to prevent "denom" from getting too low or even negative!
                      denom1 = denom1 + dXdep*val1
                  endif
                  
                  dlam = fv/denom1
                  
                  
                  depP(2) = dlam*2.d0*sig(2)/Xv/Xv
                  depP(5) = dlam*4.d0*sig(5)/St/St     ! note that these terms are the plastic strain direction for 2e23 etc! 
                  
                  if(neg1) epT = epT + dlam*val1
                  
              endif
              
              
              
              if(iplast1.gt.0) then
                  sig(1) = sig(1) - Del(1,1)*depP(1) - Del(1,2)*depP(2)
                  sig(2) = sig(2) - Del(2,1)*depP(1) - Del(2,2)*depP(2)
                  sig(4) = sig(4) - Del(3,3)*depP(4)
                  sig(5) = sig(5) - Del(4,4)*depP(5)
                  sig(6) = sig(6) - Del(5,5)*depP(6)
              endif
              
              END DO !while
              
              do i1 = 1,6
                  h1mat(i1) = sig(i1) 
                  h1mat(i1+6) = eps(i1)
              end do !i1
              h1mat(15) = epP
              h1mat(16) = epT
              
              ! proceed with damage computation
              
              sigST(1) = Del(1,1)*eps(1)+Del(1,2)*eps(2)
              sigST(2) = Del(2,1)*eps(1)+Del(2,2)*eps(2)
              sigST(4) = Del(3,3)*eps(4)
              sigST(5) = Del(4,4)*eps(5)
              sigST(6) = Del(5,5)*eps(6)
              
              if(hnmat(13).gt.1.d-32.or.initP) then
              taup = sigST(4)*eps(4)+sigST(6)*eps(6)
              if(eps(1).gt.0.d0) taup = taup + sigST(1)*eps(1)
              taup = dsqrt(taup)
              if(taup.le.hnmat(13)) then
                  taup = hnmat(13)    
                  h1mat(13) = hnmat(13)
              else
                  h1mat(13) = taup
              endif
              
              if(initP) tau0p = taup
              
              if(taup.gt.tau0p) then
                  damp = dmaxp/Bp*
     *             ((1.d0+Bp)/(1.d0+Bp*dexp(-Ap*(taup-tau0p)))-1.d0)                  
              else
                  damp = 0.d0
              endif
              
              else
                  h1mat(13) = hnmat(13)
                  damp = 0.d0
              endif
              
              if(hnmat(14).gt.1.d-32.or.initT) then
              taut = sigST(5)*eps(5)
              if(eps(2).gt.0.d0) then
                  taut = taut + sigST(2)*eps(2)
              endif
              taut = dsqrt(taut)
              if(taut.le.hnmat(14)) then
                  taut = hnmat(14)    
                  h1mat(14) = hnmat(14)
              else
                  h1mat(14) = taut
              endif
              
              if(initT) tau0t = taut
              
              if(taut.gt.tau0t) then
                  damt = dmaxt/Dt*
     *             ((1.d0+Dt)/(1.d0+Dt*dexp(-Cdt*(taut-tau0t)))-1.d0)                  
              else
                  damt = 0.d0
              endif
              
              else
                  h1mat(14) = hnmat(14)
                  damt = 0.d0
              endif
              
              h1mat(17) = tau0p
              h1mat(18) = tau0t

              damt = dmax1(damp, damt)
              
              sig(1) = sig(1)*(1.d0-damp)
              sig(2) = sig(2)*(1.d0-damt)
              sig(3) = 0.d0
              sig(4) = sig(4)*(1.d0-damp)
              sig(5) = sig(5)*(1.d0-damt)
              sig(6) = sig(6)*(1.d0-damp)
              
              
          
              ! if the isotropy axis L corresponds to the local axis 2, then reorder the stress and material stiffness components accordingly before rerutning:
              if(idir.eq.2) then  ! if the isotropy axis is local axis 2, then reorder the strain components
                  do i1 = 1,6
                      Del0(i1,1) = sig(idc(i1))    
                  end do !i1
      
                  do i1 = 1,6
                      sig(i1) = Del0(i1,1)    
                  end do !i1

                  Del0 = Del
                  
                  do i1 = 1,5
                      do i2 = 1,5
                          Del(i1,i2) = Del0(idc(i1),idc(i2))        
                      end do !i2
                  end do !i1 
              endif
              
              
              
              
            elseif(etype.eq.1) then ! elseif(etype.eq.'TRUSS'.or.etype.eq.'truss') then

             
            elseif(etype.eq.10.or.etype.eq.11) then ! elseif(etype.eq.'SPRIN'.or.etype.eq.'sprin') then
            !write(101,*) 'nst=',nst, Del
             Del = 0.d0
             Del(1,1) = E
             
             sig(1) = E*eps(1)
             
             
            elseif(etype.eq.21) then ! elseif(etype.eq.'BEAM'.or.etype.eq.'beam') then
            !write(101,*) 'nst=',nst, Del
             
             
                              
                
                
                
                
                
                
                
            endif
      
            val1 = sig(1)*sig(1) + sig(2)*sig(2) + sig(3)*sig(3)
     *            + sig(4)*sig(4) + sig(5)*sig(5) + sig(6)*sig(6)       
            
            
      ! add a trap for errors in stress update!
            
      if(val1.ne.val1) then
          write(*,*) 'Fatal error in matCLT: NaN obtained in stress!'
          write(*,*) 'strain:'
          write(*,*) eps
          write(*,*) 'stress:'
          write(*,*) sig
          write(*,*) 'program will be terminated'
          
          
          write(*,*) hnmat
          
          
          stop
          
      endif
      
      SUV1(110) = dmax1(epP,epT)
            
      return
      end subroutine mat_CLT