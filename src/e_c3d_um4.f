!
!     CalculiX - A 3-dimensional finite element program
!              Copyright (C) 1998-2019 Guido Dhondt
!
!     This program is free software; you can redistribute it and/or
!     modify it under the terms of the GNU General Public License as
!     published by the Free Software Foundation(version 2);
!     
!
!     This program is distributed in the hope that it will be useful,
!     but WITHOUT ANY WARRANTY; without even the implied warranty of 
!     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the 
!     GNU General Public License for more details.
!
!     You should have received a copy of the GNU General Public License
!     along with this program; if not, write to the Free Software
!     Foundation, Inc., 675 Mass Ave, Cambridge, MA 02139, USA.
!
      subroutine e_c3d_um4(co,kon,lakonl,p1,p2,omx,bodyfx,nbody,s,sm,
     &  ff,nelem,nmethod,elcon,nelcon,rhcon,nrhcon,alcon,nalcon,alzero,
     &  ielmat,ielorien,norien,orab,ntmat_,
     &  t0,t1,ithermal,vold,iperturb,nelemload,
     &  sideload,xload,nload,idist,sti,stx,iexpl,plicon,
     &  nplicon,plkcon,nplkcon,xstiff,npmat_,dtime,
     &  matname,mi,ncmat_,mass,stiffness,buckling,rhsi,intscheme,
     &  ttime,time,istep,iinc,coriolis,xloadold,reltime,
     &  ipompc,nodempc,coefmpc,nmpc,ikmpc,ilmpc,veold,
     &  ne0,ipkon,thicke,
     &  integerglob,doubleglob,tieset,istartset,iendset,ialset,ntie,
     &  nasym,nstate_,xstateini,xstate,ielprop,prop)
!
!     INPUT:
!
!     co(1..3,i)         coordinates of node i
!     kon(*)             contains the topology of all elements. The
!                        topology of element i starts at kon(ipkon(i)+1)
!                        and continues until all nodes are covered. The
!                        number of nodes depends on the element label
!     lakonl             label of current element nelem (character*8)
!     p1(1..3)           coordinates of a point on the rotation axis
!                        (if applicable)
!     p2(1..3)           unit vector on rotation axis (if applicable)
!     omx                rotational speed square
!     bodyfx(1..3)       acceleration vector
!     nbody              number of body loads
!     nelem              element number
!     nmethod            procedure:
!                        1: static analysis
!                        2: frequency analysis  
!                        3: buckling analysis 
!                        4: (linear or nonlinear) dynamic analysis 
!                        5: steady state dynamics analysis 
!                        6: Coriolis frequency calculation 
!                        7: flutter frequency calculation 
!                        8:  magnetostatics 
!                        9:  magnetodynamics 
!                        10: electromagnetic eigenvalue problems 
!                        11: superelement creation or Green function 
!                            calculation 
!                        12: sensitivity analysis  
!     elcon              elastic constants (cf. List of variables and
!                        their meaning in the User's Manual)
!     nelcon             integers describing the elastic constant fields
!                        (cf. User's Manual)
!     rhcon              density constants (cf. User's Manual)
!     nrhcon             integers describing the density constant fields
!                        (cf. User's Manual)
!     alcon              thermal expansion constants (cf. User's Manual)
!     nalcon             integers describing the thermal expansion 
!                        constants (cf. User's Manual)
!     alzero             thermal expansion reference values (cf. User's Manual)
!     ielmat(i)          material for element i
!     ielorien(i)        orientation for element i
!     norien             number of orientations
!     orab(7,*)          description of all local coordinate systems.
!                        (cf. List of variables and their meaning in the
!                        User's manual)
!     ntmat_             maximum number of material temperature points
!     t0(i)              temperature in node i at start of calculation
!     t1(i)              temperature in node i at the end of the current
!                        increment
!     ithermal           cf. ithermal(1) in the List of variables and
!                        their meaning in the User's Manual
!     vold(0..mi(2),i)   value of the variables in node i at the end
!                        of the previous iteration
!     iperturb(*)        describes the kind of nonlinearity of the
!                        calculation, cf. User's Manual
!     nelemload          field describing facial distributed load (cf.
!                        User's Manual)
!     sideload           field describing facial distributed load (cf.
!                        User's Manual)
!     xload              facial distributed load values (cf.
!                        User's Manual)
!     nload              number of facial distributed loads
!     idist              0: no distributed forces in the model
!                        1: distributed forces are present in the model
!                        (body forces or thermal loads or residual 
!                        stresses or distributed facial loads)
!     sti(i,j,k)         stress component i in integration point j
!                        of element k at the end of the previous step
!     stx(i,j,k)         stress component i in integration point j
!                        of element k at the end of a static step
!                        describing a reference buckling load
!     iexpl              0: structure: implicit dynamics,
!                           fluid: incompressible
!     iexpl              1: structure: implicit dynamics,
!                           fluid: compressible
!     iexpl              2: structure: explicit dynamics,
!                           fluid: incompressible
!     iexpl              3: structure: explicit dynamics,
!                           fluid: compressible
!     plicon,nplicon     fields describing isotropic hardening of
!                        a plastic material or spring constants of
!                        a nonlinear spring (cf. User's Manual)
!     plkcon,nplkcon     fields describing kinematic hardening of
!                        a plastic material or gap conductance
!                        constants (cf. User's Manual)
!     xstiff(i,j,k)      stiffness (i=1...21) and conductivity
!                        (i=22..27) constants in integration point j
!                        of element k
!     npmat_             maximum number of plastic constants
!     dtime              length of present time increment
!     matname(i)         name of material i
!     mi(1)              max # of integration points per element (max
!                        over all elements)
!     mi(2)              max degree of freedom per node (max over all
!                        nodes) in fields like v(0:mi(2))...
!     mi(3)              max number of layers in the structure
!     ncmat_             max number of elastic constants
!     mass(1)            if 1: mass matrix needed, else not
!     mass(2)            if 1: heat capacity matrix needed, else not
!     stiffness          if 1: stiffness matrix needed, else not
!     buckling           if 1: linear buckling calculation, else not
!     rhsi               if 1: right hand side needed, else not
!     intscheme          1: integration point scheme for the calculation
!                           of the initial acceleration in a dynamic
!                           step
!                        0: any other case
!     ttime              total time at the start of the present increment
!     time               step time at the end of the present increment
!     istep              current step number
!     iinc               current increment number within the actual step
!     coriolis           if 1: Coriolis forces are taken into account,
!                              else not
!     xloadold           load at the end of the previous increment
!                        (cf. User's Manual)
!     reltime            relative step time (between 0 and 1)
!     ipompc(i)          pointer into field nodempc and coefmpc for
!                        MPC i
!     nodempc            field containing the nodes and dof's of all 
!                        MPC's (cf. User's Manual)
!     coefmpc            field containing the coefficients of all
!                        MPC's  (cf. User's Manual)
!     nmpc               number of MPC's in the model
!     ikmpc(i)           field containing an integer code number 
!                        describing the dependent dof of some MPC:
!                        ikmpc(i)=8*(node-1)+dir, where the dependent
!                        dof is applied in direction dir of node "node"
!                        ikmpc is sorted in ascending order
!     ilmpc(i)           MPC number corresponding to ikmpc(i) (cf.
!                        User's manual)
!     veold(j,i)         time rate of variable j in node i at the end
!                        of the previous iteration
!     ne0                element number before the first contact element;
!                        contact elements are appended after ne0
!     ipkon(i)           points to the location in field kon preceding
!                        the topology of element i
!     thicke(j,i)        thickness of layer j in node i
!     integerglob        integer field needed for determining the
!                        interface loading of a submodel
!     doubleglob         real field needed for determining the
!                        interface loading of a submodel
!     tieset(1..3,*)     tie character information for tie i (cf.
!                        User's Manual)
!     istartset          integer describing set information (cf.
!                        User's Manual)
!     iendset            integer describing set information (cf.
!                        User's Manual)
!     ialset             integer describing set information (cf.
!                        User's Manual)
!     ntie               number of ties in the model
!     nasym              1: asymmetric contributions, else purely
!                        symmetric
!     ielprop(i)         points to the location in field prop preceding
!                        the properties of element i
!     prop(*)            contains the properties and some beam 
!                        elements (cf. User's Manual)
!
!
!     OUTPUT:
!
!     s                  element stiffness matrix
!     sm                 element mass matrix
!     ff                 element load vector
!     xload              facial distributed load values (cf.
!                        User's Manual)
!     nmethod            may be changed by the user, e.g. a
!                        change to 0 for negative Jacobians leads 
!                        to a program exit in the calling program
!                        for the other value: cf. above
!

!
      integer mass,stiffness,buckling,rhsi,coriolis
!
      character*8 lakonl
      character*20 sideload(*)
      character*80 matname(*),amat
      character*81 tieset(3,*)
!
      integer um4pl_active
      integer konl(26),nelemload(2,*),nbody,nelem,mi(*),kon(*),
     &  ielprop(*),index,mattyp,iperturb(*),nload,idist,
     &  ithermal(*),i,j,k,i1,nmethod,kk,nelcon(2,*),nrhcon(*),
     &  nalcon(2,*),
     &  ielmat(mi(3),*),ielorien(mi(3),*),ipkon(*),indexe,
     &  ntmat_,nope,norien,ihyper,iexpl,kode,imat,iorien,istiff,idof,node,
     &  ncmat_,intscheme,istep,iinc,ipompc(*),nodempc(3,*),
     &  nmpc,ikmpc(*),ilmpc(*),ne0,ndof,istartset(*),iendset(*),
     &  ialset(*),ntie,integerglob(*),nasym,nplicon(0:ntmat_,*),
     &  nplkcon(0:ntmat_,*),npmat_,jjj,nstate_
!
      real*8 xstate(nstate_,mi(1),*),xstateini(nstate_,mi(1),*)
      real*8 stini(4,20),stnew(4,20)
      integer ll
!
      real*8 co(3,*),xl(3,20),veold(0:mi(2),*),rho,s(60,60),bodyfx(3),
     &  ff(60),elconloc(ncmat_),coords(3),p1(3),
     &  p2(3),eth(6),rhcon(0:1,ntmat_,*),reltime,prop(*),tm(3,3),
     &  alcon(0:6,ntmat_,*),alzero(*),orab(7,*),t0(*),t1(*),
     &  xloadold(2,*),vold(0:mi(2),*),xload(2,*),omx,e,un,um,tt,
     &  sm(60,60),sti(6,mi(1),*),stx(6,mi(1),*),t0l,t1l,coefmpc(*),
     &  stiff(21),thicke(mi(3),*),doubleglob(*),dl,e2(3),e3(3),
     &  plicon(0:2*npmat_,ntmat_,*),plkcon(0:2*npmat_,ntmat_,*),
     &  xstiff(27,mi(1),*),plconloc(802),dtime,ttime,time,tmg(24,24),
     &  a,xi11,xi12,xi22,xk,e1(3),offset1,offset2,y1,y2,y3,z1,z2,z3,
     &  sg(24,24), h, Dm(3,3),q1,dd,
     &  Nrs(4), dNr(4), dNs(4),x(4,3), xc(3),
     &  Jm(2,2), xg(4,3), invJm(2,2), detinvJm, detJm, dNx(4), dNy(4),
     &  bm(3,24), g_p(4,3), Kmem(24,24),ri,si,Kb(24,24), bb(3,24),
     &  bs(2,24), Ks(24,24), Ds(2,2), Db(3,3), Gt,Kshell(24,24),kdmax,
     &  m_3t(6,6), N_u(6,24),Mshell(24,24),gpthick(3,2),dett,dettt,
     &  Qin(3,3),Qs(2,2),Qinavg(3,3),Qsavg(2,2),wmax,zres,
     &  elcon(0:ncmat_,ntmat_,*),uegpl(24),ushpl(24),Vnpl(4,3),
     &  ETpl(3,12,4),gampl(4),
     &  xg0(4,3),xgd(4,3),vl6(6,4),r0(3,3,4),uloc(24),yloc(4,3),
     &  xdp(4,3),xdm(4,3),vlp(6,4),vlm(6,4),fp(24),fm(24),htu,hru,htl
      logical mitcmem,warped
!
      intent(in) co,kon,lakonl,p1,p2,omx,bodyfx,nbody,
     &  nelem,elcon,nelcon,rhcon,nrhcon,alcon,nalcon,alzero,
     &  ielmat,ielorien,norien,orab,ntmat_,
     &  t0,t1,ithermal,vold,iperturb,nelemload,
     &  sideload,nload,idist,sti,stx,iexpl,plicon,
     &  nplicon,plkcon,nplkcon,xstiff,npmat_,dtime,
     &  matname,mi,ncmat_,mass,stiffness,buckling,rhsi,intscheme,
     &  ttime,time,istep,iinc,coriolis,xloadold,reltime,
     &  ipompc,nodempc,coefmpc,nmpc,ikmpc,ilmpc,veold,
     &  ne0,ipkon,thicke,
     &  integerglob,doubleglob,tieset,istartset,iendset,ialset,ntie,
     &  nasym,ielprop,prop
     
      intent(inout) s,sm,ff,xload,nmethod
      indexe=ipkon(nelem)
      !         
      ! Gauss points(4):
      g_p(1,1) = -0.577350269189626
      g_p(2,1) = +0.577350269189626       
      g_p(3,1) = +0.577350269189626 
      g_p(4,1) = -0.577350269189626  
      !   
      g_p(1,2) = -0.577350269189626 
      g_p(2,2) = -0.577350269189626       
      g_p(3,2) = +0.577350269189626 
      g_p(4,2) = +0.577350269189626
      !    
      g_p(1,3) = +1.000000000000000 
      g_p(2,3) = +1.000000000000000       
      g_p(3,3) = +1.000000000000000 
      g_p(4,3) = +1.000000000000000 
      !      
      gpthick(1,1) = +1.d0
      gpthick(2,1) =  0.d0
      gpthick(3,1) = -1.d0
      gpthick(1,2) = 2.d0/6.d0
      gpthick(2,2) = 8.d0/6.d0
      gpthick(3,2) = 2.d0/6.d0 
      
!
!     material and orientation
!
      imat=ielmat(1,nelem)
      amat=matname(imat)
      if(norien.gt.0) then
         iorien=ielorien(1,nelem)
      else
         iorien=0
      endif
!     
      if(nelcon(1,imat).lt.0) then
         ihyper=1
      else
         ihyper=0
      endif
!
!     properties of the cross section
!
      index=ielprop(nelem)
      h = prop(index+1)	! general beam section  shell section?! 
      dett  = h/2.d0
      dettt = h**3/8.d0
      ! ********************************************************** 
      nope = 4 ! number of element nodes
      ndof = 6 ! u,v,w,rx,ry,rz
      ! ********************************************************** 
      !
      !     initialisation for distributed forces
      !
      if(rhsi.eq.1) then
        if(idist.ne.0) then
          ff(:) = 0.d0
        endif
      endif
      !
      !     displacements for 2nd order static and modal theory
      !
      if((iperturb(1).eq.1).and.(stiffness.eq.1).and.
     &     (buckling.eq.0)) then
         write(*,*) '*ERROR in e_c3d_um4: no perturbation'
         write(*,*) '       calculation for this type of element'
         call exit(201)
      endif
      !
      if((buckling.eq.1).or.(coriolis.eq.1)) then
         write(*,*) '*ERROR in e_c3d_um4: no buckling'
         write(*,*) '       calculation for this type of element'
         call exit(201)
      endif  
      !
      !     initialization for the body forces
      !     
      if(rhsi.eq.1) then
         if(nbody.ne.0) then
            write(*,*) '*ERROR in e_c3d_um4: no body forces'
            write(*,*) '       for this type of element'
            call exit(201)
         endif
      endif
      !     
      if(buckling.eq.1) then
         write(*,*) '*ERROR in e_c3d_um4: no buckling '
         write(*,*) '       calculation for this type of element'
         call exit(201)
      endif      
      !
      !     computation of the coordinates of the local nodes
      !
      do i=1,nope
         konl(i)=kon(indexe+i)
         do j=1,3
            xl(j,i) = co(j,konl(i))
            xg(i,j) = co(j,konl(i))
         enddo
      enddo 
      !
      ! element frame & transformation matrix tm (e1,e2,e3)T              
      call us4_csys(xg,tm,tmg)
      ! nodal coordinates in element frame:
      x(1,:) = matmul(tm,xg(1,:))
      x(2,:) = matmul(tm,xg(2,:))
      x(3,:) = matmul(tm,xg(3,:))
      x(4,:) = matmul(tm,xg(4,:))   
      !
      Dm(:,:) = 0.d0
      Db(:,:) = 0.d0
      Ds(:,:) = 0.d0
      Qinavg(:,:) = 0.d0
      Qsavg(:,:) = 0.d0
      !
      kode=nelcon(1,imat)
      !
      if(kode.eq.2.or.kode.eq.-51) then
!        kode = -51: isotropic elastic with *PLASTIC
         mattyp=1
      else
         mattyp=0
      endif
      !     
      !     material data and local stiffness matrix
      !     
      istiff=0
      if(ithermal(1).eq.0) then
        t0l=0.d0
        t1l=0.d0
      endif
      do jjj = 1,3  ! workaround for thermals
        call materialdata_me(elcon,nelcon,rhcon,nrhcon,alcon,nalcon,
     &     imat,amat,iorien,coords,orab,ntmat_,stiff,rho,
     &     nelem,ithermal,alzero,mattyp,t0l,t1l,
     &     ihyper,istiff,elconloc,eth,kode,plicon,
     &     nplicon,plkcon,nplkcon,npmat_,
     &     plconloc,mi(1),dtime,kk,
     &     xstiff,ncmat_,iperturb)
        !
        e   = xstiff(1,jjj,1)
        un  = xstiff(2,jjj,1)
        rho = rhcon(1,1,imat)
        !
        call us3_linel_Qi(e,un,Qin,Qs) 
        !
        Dm = Dm+Qin*gpthick(jjj,2)*dett
        Db = Db+Qin*((gpthick(jjj,1))**2)*gpthick(jjj,2)*dettt 
        Ds = Ds+Qs*gpthick(jjj,2)*dett 
        Qinavg = Qinavg+Qin*gpthick(jjj,2)
        Qsavg = Qsavg+Qs*gpthick(jjj,2)
      enddo 
      !
      !     warp check: deviation of the nodal coordinates from the
      !     element mean plane, relative to the element size
      !
      wmax = 0.d0
      do i = 1,3
        do k = 1,4
          if(abs(x(k,i)).gt.wmax) wmax = abs(x(k,i))
        enddo
      enddo
      zres = 0.d0
      do k = 1,4
        if(abs(x(k,3)).gt.zres) zres = abs(x(k,3))
      enddo
      warped = .false.
      if(wmax.gt.0.d0) then
        if(zres.gt.1.d-4*wmax) warped = .true.
      endif
!
!     NLGEOM: corotational frame from the deformed configuration
!     (flat path only; pure corotational, no state tracking, so no
!     xstate conflict with the UM5 plastic state). The local
!     coordinates x and the transformations tm/tmg are overridden
!     with the corotational ones.
!
      if(iperturb(2).eq.1) then
        do i=1,nope
          do j=1,3
            xg0(i,j)=co(j,konl(i))
            xgd(i,j)=xg(i,j)+vold(j,konl(i))
          enddo
          do j=1,6
            vl6(j,i)=vold(j,konl(i))
          enddo
        enddo
        call cora_setup(xgd,xg0,vl6,nope,r0,0,tm,tmg,x,uloc,yloc)
      endif
      !
      ! stiffness and mass matrix
      !
      mitcmem = .true.
      if(lakonl(4:4).eq.'C') mitcmem = .false.
!
!     elastoplastic (total-strain J2, layered) path: needs the
!     current displacements; *PLASTIC card present
!
      if((lakonl(2:3).eq.'M4').and.
     &     (um4pl_active(nplicon,ntmat_,npmat_,imat).eq.1)) then
        if(ithermal(1).ne.0) then
          write(*,*) '*ERROR in e_c3d_um4: thermal loading not'
          write(*,*) '       supported with plasticity for UM4'
          call exit(201)
        endif
        do i=1,4
          do j=1,6
            uegpl(j+(i-1)*6)=vold(j,konl(i))
          enddo
        enddo
        if(warped) then
          E=elcon(1,1,imat)
          un=elcon(2,1,imat)
          call um4w_dirs(xg,konl,Vnpl)
          call um4pl_Kw(xg,Vnpl,h,uegpl,E,un,Qs,mitcmem,
     &         plicon,nplicon,npmat_,ntmat_,imat,Kshell)
          call um4w_mass(xg,h,rho,Mshell,konl)
          if(iperturb(2).eq.1) then
!           NLGEOM warped: consistent tangent by element level central
!           finite differences of the projected warped plastic fint
!           (um4pl_fintgN_warped_cora)
            htu=0.d0
            do i=1,nope
              j=i+1
              if(j.gt.nope) j=1
              dd=dsqrt((xg0(j,1)-xg0(i,1))**2
     &             +(xg0(j,2)-xg0(i,2))**2+(xg0(j,3)-xg0(i,3))**2)
              if(dd.gt.htu) htu=dd
            enddo
            htu=1.d-6*htu
            hru=1.d-6
            do idof=1,24
              node=(idof-1)/6+1
              k=idof-6*(node-1)
              if(k.le.3) then
                htl=htu
              else
                htl=hru
              endif
              do i=1,nope
                do j=1,3
                  xdp(i,j)=xgd(i,j)
                  xdm(i,j)=xgd(i,j)
                enddo
                do j=1,6
                  vlp(j,i)=vl6(j,i)
                  vlm(j,i)=vl6(j,i)
                enddo
              enddo
              if(k.le.3) then
                xdp(node,k)=xdp(node,k)+htl
                xdm(node,k)=xdm(node,k)-htl
              else
                vlp(k,node)=vlp(k,node)+htl
                vlm(k,node)=vlm(k,node)-htl
              endif
              call um4pl_fintgN_warped_cora(xdp,xg0,vlp,r0,nope,konl,
     &             x,h,Qs,mitcmem,E,un,plicon,nplicon,npmat_,ntmat_,
     &             imat,fp)
              call um4pl_fintgN_warped_cora(xdm,xg0,vlm,r0,nope,konl,
     &             x,h,Qs,mitcmem,E,un,plicon,nplicon,npmat_,ntmat_,
     &             imat,fm)
              do i=1,24
                s(i,idof)=(fp(i)-fm(i))/(2.d0*htl)
              enddo
            enddo
            do i=1,24
              do j=i+1,24
                dd=0.5d0*(s(i,j)+s(j,i))
                s(i,j)=dd
                s(j,i)=dd
              enddo
            enddo
            Mshell=matmul(matmul(transpose(tmg),Mshell),tmg)
            do i=1,ndof*nope
              do j=1,ndof*nope
                sm(i,j)=Mshell(i,j)
              enddo
            enddo
            return
          endif
        else
          if(iperturb(2).eq.1) then
!           NLGEOM flat: corotational local displacements uloc
            do k=1,24
              ushpl(k)=uloc(k)
            enddo
          else
            do i=1,4
              do j=1,3
                ushpl(6*(i-1)+j)=tm(j,1)*vold(1,konl(i))
     &               +tm(j,2)*vold(2,konl(i))
     &               +tm(j,3)*vold(3,konl(i))
                ushpl(6*(i-1)+3+j)=tm(j,1)*vold(4,konl(i))
     &               +tm(j,2)*vold(5,konl(i))
     &               +tm(j,3)*vold(6,konl(i))
              enddo
            enddo
          endif
          call um4_center(x,gampl)
          call um4_tri_et(x,gampl,ETpl)
          E=elcon(1,1,imat)
          un=elcon(2,1,imat)
          call um4pl_Kf(x,ETpl,h,ushpl,E,un,plicon,nplicon,
     &         npmat_,ntmat_,imat,Kshell)
          call um4_Ks(x,Ds,Ks)
          Kshell=Kshell+Ks
          if(iperturb(2).eq.1) then
            call um4_Km(x,Dm,Kmem)
            kdmax=0.d0
            do k=1,24
              if(kdmax.lt.dabs(Kmem(k,k)+Ks(k,k)))
     &           kdmax=dabs(Kmem(k,k)+Ks(k,k))
            enddo
          else
            kdmax=0.d0
            do k=1,24
              if(kdmax.lt.dabs(Kshell(k,k)))
     &           kdmax=dabs(Kshell(k,k))
            enddo
          endif
          Kshell(6,6)=kdmax/10000.d0
          Kshell(12,12)=kdmax/10000.d0
          Kshell(18,18)=kdmax/10000.d0
          Kshell(24,24)=kdmax/10000.d0
          call us4_M(x,h,rho,Mshell)
          if(iperturb(2).eq.1) then
!           NLGEOM flat: consistent tangent by element level central
!           finite differences of the actual plastic corotational
!           fint (um4pl_fintg_cora)
            htu=0.d0
            do i=1,nope
              j=i+1
              if(j.gt.nope) j=1
              dd=dsqrt((xg0(j,1)-xg0(i,1))**2
     &             +(xg0(j,2)-xg0(i,2))**2+(xg0(j,3)-xg0(i,3))**2)
              if(dd.gt.htu) htu=dd
            enddo
            htu=1.d-6*htu
            hru=1.d-6
            do idof=1,24
              node=(idof-1)/6+1
              k=idof-6*(node-1)
              if(k.le.3) then
                htl=htu
              else
                htl=hru
              endif
              do i=1,nope
                do j=1,3
                  xdp(i,j)=xgd(i,j)
                  xdm(i,j)=xgd(i,j)
                enddo
                do j=1,6
                  vlp(j,i)=vl6(j,i)
                  vlm(j,i)=vl6(j,i)
                enddo
              enddo
              if(k.le.3) then
                xdp(node,k)=xdp(node,k)+htl
                xdm(node,k)=xdm(node,k)-htl
              else
                vlp(k,node)=vlp(k,node)+htl
                vlm(k,node)=vlm(k,node)-htl
              endif
              call um4pl_fintg_cora(xdp,xg0,vlp,r0,nope,x,ETpl,h,
     &             Ds,kdmax,E,un,plicon,nplicon,npmat_,ntmat_,imat,fp)
              call um4pl_fintg_cora(xdm,xg0,vlm,r0,nope,x,ETpl,h,
     &             Ds,kdmax,E,un,plicon,nplicon,npmat_,ntmat_,imat,fm)
              do i=1,24
                s(i,idof)=(fp(i)-fm(i))/(2.d0*htl)
              enddo
            enddo
            do i=1,24
              do j=i+1,24
                dd=0.5d0*(s(i,j)+s(j,i))
                s(i,j)=dd
                s(j,i)=dd
              enddo
            enddo
            Mshell=matmul(matmul(transpose(tmg),Mshell),tmg)
            do i=1,ndof*nope
              do j=1,ndof*nope
                sm(i,j)=Mshell(i,j)
              enddo
            enddo
            return
          endif
          Kshell=matmul(matmul(transpose(tmg),Kshell),tmg)
        endif
        dd=0.d0
        do i=1,24
          do j=1,24
            if(dd.lt.dabs(Kshell(i,j))) dd=dabs(Kshell(i,j))
          enddo
        enddo
        do i=1,ndof*nope
          do j=1,ndof*nope
            s(i,j)=Kshell(i,j)
            sm(i,j)=Mshell(i,j)
          enddo
        enddo
        return
      endif
!
!     UM5: incremental (flow-theory) elastoplastic path; the state
!     comes from xstateini (start of increment), layout and guards
!     as documented in UM4_CONVENTIONS.md
!
      if((lakonl(2:3).eq.'M5').and.
     &     (um4pl_active(nplicon,ntmat_,npmat_,imat).eq.1)) then
        if(ithermal(1).ne.0) then
          write(*,*) '*ERROR in e_c3d_um4: thermal loading not'
          write(*,*) '       supported with plasticity for UM5'
          call exit(201)
        endif
        if(nstate_.lt.4.or.mi(1).lt.20) then
          write(*,*) '*ERROR in e_c3d_um4: UM5 needs per-point state:'
          write(*,*) '       *DEPVAR 4 on the material and'
          write(*,*) '       *USER ELEMENT,TYPE=UM5,...,INTEGRATION'
          write(*,*) '       POINTS=20'
          call exit(201)
        endif
        do i=1,4
          do ll=1,20
            stini(i,ll)=xstateini(i,ll,nelem)
          enddo
        enddo

        do i=1,4
          do j=1,6
            uegpl(j+(i-1)*6)=vold(j,konl(i))
          enddo
        enddo
        if(warped) then
          E=elcon(1,1,imat)
          un=elcon(2,1,imat)
          call um4w_dirs(xg,konl,Vnpl)
          call um4plflow_Kw(xg,Vnpl,h,uegpl,E,un,Qs,mitcmem,
     &         plicon,nplicon,npmat_,ntmat_,imat,stini,Kshell)
          call um4w_mass(xg,h,rho,Mshell,konl)
          if(iperturb(2).eq.1) then
!           NLGEOM warped: consistent tangent by element level central
!           finite differences of the projected warped plastic fint
!           (um4plflow_fintgN_warped_cora, start-of-increment state
!           kept fixed)
            htu=0.d0
            do i=1,nope
              j=i+1
              if(j.gt.nope) j=1
              dd=dsqrt((xg0(j,1)-xg0(i,1))**2
     &             +(xg0(j,2)-xg0(i,2))**2+(xg0(j,3)-xg0(i,3))**2)
              if(dd.gt.htu) htu=dd
            enddo
            htu=1.d-6*htu
            hru=1.d-6
            do idof=1,24
              node=(idof-1)/6+1
              k=idof-6*(node-1)
              if(k.le.3) then
                htl=htu
              else
                htl=hru
              endif
              do i=1,nope
                do j=1,3
                  xdp(i,j)=xgd(i,j)
                  xdm(i,j)=xgd(i,j)
                enddo
                do j=1,6
                  vlp(j,i)=vl6(j,i)
                  vlm(j,i)=vl6(j,i)
                enddo
              enddo
              if(k.le.3) then
                xdp(node,k)=xdp(node,k)+htl
                xdm(node,k)=xdm(node,k)-htl
              else
                vlp(k,node)=vlp(k,node)+htl
                vlm(k,node)=vlm(k,node)-htl
              endif
              call um4plflow_fintgN_warped_cora(xdp,xg0,vlp,r0,nope,
     &             konl,x,h,Qs,mitcmem,E,un,plicon,nplicon,npmat_,
     &             ntmat_,imat,stini,fp,stnew)
              call um4plflow_fintgN_warped_cora(xdm,xg0,vlm,r0,nope,
     &             konl,x,h,Qs,mitcmem,E,un,plicon,nplicon,npmat_,
     &             ntmat_,imat,stini,fm,stnew)
              do i=1,24
                s(i,idof)=(fp(i)-fm(i))/(2.d0*htl)
              enddo
            enddo
            do i=1,24
              do j=i+1,24
                dd=0.5d0*(s(i,j)+s(j,i))
                s(i,j)=dd
                s(j,i)=dd
              enddo
            enddo
            Mshell=matmul(matmul(transpose(tmg),Mshell),tmg)
            do i=1,ndof*nope
              do j=1,ndof*nope
                sm(i,j)=Mshell(i,j)
              enddo
            enddo
            return
          endif
        else
          if(iperturb(2).eq.1) then
!           NLGEOM flat: corotational local displacements uloc
            do k=1,24
              ushpl(k)=uloc(k)
            enddo
          else
            do i=1,4
              do j=1,3
                ushpl(6*(i-1)+j)=tm(j,1)*vold(1,konl(i))
     &               +tm(j,2)*vold(2,konl(i))
     &               +tm(j,3)*vold(3,konl(i))
                ushpl(6*(i-1)+3+j)=tm(j,1)*vold(4,konl(i))
     &               +tm(j,2)*vold(5,konl(i))
     &               +tm(j,3)*vold(6,konl(i))
              enddo
            enddo
          endif
          call um4_center(x,gampl)
          call um4_tri_et(x,gampl,ETpl)
          E=elcon(1,1,imat)
          un=elcon(2,1,imat)
          call um4plflow_Kf(x,ETpl,h,ushpl,E,un,plicon,nplicon,
     &         npmat_,ntmat_,imat,stini,Kshell)
          call um4_Ks(x,Ds,Ks)
          Kshell=Kshell+Ks
          if(iperturb(2).eq.1) then
            call um4_Km(x,Dm,Kmem)
            kdmax=0.d0
            do k=1,24
              if(kdmax.lt.dabs(Kmem(k,k)+Ks(k,k)))
     &           kdmax=dabs(Kmem(k,k)+Ks(k,k))
            enddo
          else
            kdmax=0.d0
            do k=1,24
              if(kdmax.lt.dabs(Kshell(k,k)))
     &           kdmax=dabs(Kshell(k,k))
            enddo
          endif
          Kshell(6,6)=kdmax/10000.d0
          Kshell(12,12)=kdmax/10000.d0
          Kshell(18,18)=kdmax/10000.d0
          Kshell(24,24)=kdmax/10000.d0
          call us4_M(x,h,rho,Mshell)
          if(iperturb(2).eq.1) then
!           NLGEOM flat: consistent tangent by element level central
!           finite differences of the actual plastic corotational
!           fint (um4plflow_fintg_cora, start-of-increment state
!           kept fixed)
            htu=0.d0
            do i=1,nope
              j=i+1
              if(j.gt.nope) j=1
              dd=dsqrt((xg0(j,1)-xg0(i,1))**2
     &             +(xg0(j,2)-xg0(i,2))**2+(xg0(j,3)-xg0(i,3))**2)
              if(dd.gt.htu) htu=dd
            enddo
            htu=1.d-6*htu
            hru=1.d-6
            do idof=1,24
              node=(idof-1)/6+1
              k=idof-6*(node-1)
              if(k.le.3) then
                htl=htu
              else
                htl=hru
              endif
              do i=1,nope
                do j=1,3
                  xdp(i,j)=xgd(i,j)
                  xdm(i,j)=xgd(i,j)
                enddo
                do j=1,6
                  vlp(j,i)=vl6(j,i)
                  vlm(j,i)=vl6(j,i)
                enddo
              enddo
              if(k.le.3) then
                xdp(node,k)=xdp(node,k)+htl
                xdm(node,k)=xdm(node,k)-htl
              else
                vlp(k,node)=vlp(k,node)+htl
                vlm(k,node)=vlm(k,node)-htl
              endif
              call um4plflow_fintg_cora(xdp,xg0,vlp,r0,nope,x,ETpl,h,
     &             Ds,kdmax,E,un,plicon,nplicon,npmat_,ntmat_,imat,
     &             stini,fp,stnew)
              call um4plflow_fintg_cora(xdm,xg0,vlm,r0,nope,x,ETpl,h,
     &             Ds,kdmax,E,un,plicon,nplicon,npmat_,ntmat_,imat,
     &             stini,fm,stnew)
              do i=1,24
                s(i,idof)=(fp(i)-fm(i))/(2.d0*htl)
              enddo
            enddo
            do i=1,24
              do j=i+1,24
                dd=0.5d0*(s(i,j)+s(j,i))
                s(i,j)=dd
                s(j,i)=dd
              enddo
            enddo
            Mshell=matmul(matmul(transpose(tmg),Mshell),tmg)
            do i=1,ndof*nope
              do j=1,ndof*nope
                sm(i,j)=Mshell(i,j)
              enddo
            enddo
            return
          endif
          Kshell=matmul(matmul(transpose(tmg),Kshell),tmg)
        endif
        do i=1,ndof*nope
          do j=1,ndof*nope
            s(i,j)=Kshell(i,j)
            sm(i,j)=Mshell(i,j)
          enddo
        enddo
        return
      endif
!
      if(warped) then
!
!       covariant shell formulation with per-node directors
!       (dof are global translations and rotations)
!
        Qinavg = 0.5d0*Qinavg
        Qsavg = 0.5d0*Qsavg
        if(iperturb(2).eq.1) then
!         NLGEOM warped: covariant stiffness on the reference
!         geometry in the corotational local frame (x), shared
!         directors rotated into it; global tangent via cora
          call um4w_rotxnav(tm,1)
          call um4w_shell(x,h,Qinavg,Qsavg,mitcmem,Kshell,konl)
          call um4w_rotxnav(tm,0)
          call um4w_mass(xg,h,rho,Mshell,konl)
          call cora_tangenta(xgd,xg0,vl6,nope,r0,0,Kshell,Dm,s,60)
          Mshell=matmul(matmul(transpose(tmg),Mshell),tmg)
          do i=1,ndof*nope
            do j=1,ndof*nope
              sm(i,j) = Mshell(i,j)
            enddo
          enddo
          return
        endif
        call um4w_shell(xg,h,Qinavg,Qsavg,mitcmem,Kshell,konl)
        call um4w_mass(xg,h,rho,Mshell,konl)
        do i=1,ndof*nope
          do j=1,ndof*nope
            s(i,j)  = Kshell(i,j)
            sm(i,j) = Mshell(i,j)
          enddo
        enddo
        return
      endif
      call us4_Kb(x,Db,Kb)
      call um4_Ks(x,Ds,Ks)
      call um4_Km(x,Dm,Kmem) 
      call us4_M(x,h,rho,Mshell)
      !
      Kshell = Kmem + Kb + Ks
      ! artificial drilling stiffness (Krotz) in orede to avoid singularities 
      kdmax = 0.d0      
      do k = 1,24
        if(kdmax.LT.abs(Kshell(k,k))) then
          kdmax = abs(Kshell(k,k))
        endif
      enddo
      Kshell(6,6)   = kdmax/10000.d0
      Kshell(12,12) = kdmax/10000.d0
      Kshell(18,18) = kdmax/10000.d0
      Kshell(24,24) = kdmax/10000.d0        
      !
      Mshell = matmul(matmul(transpose(tmg),Mshell),(tmg))  
      if(iperturb(2).eq.1) then
!       corotational global tangent (projector + geometric stiffness)
        call cora_tangenta(xgd,xg0,vl6,nope,r0,0,Kshell,Dm,s,60)
      else
        Kshell = matmul(matmul(transpose(tmg),Kshell),(tmg))
        do i=1,ndof*nope
          do j=1,ndof*nope
            s(i,j)  = Kshell(i,j)
          enddo
        enddo
      endif
      !
      do i=1,ndof*nope
        do j=1,ndof*nope
          sm(i,j) = Mshell(i,j)
        enddo
      enddo            
      !
      return
      end

