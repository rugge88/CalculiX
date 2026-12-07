!
!     CalculiX - A 3-dimensional finite element program
!              Copyright (C) 1998-2022 Guido Dhondt
!
!     This program is free software; you can redistribute it and/or
!     modify it under the terms of the GNU General Public License as
!     published by the Free Software Foundation(version 2);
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
!     results for the UM4/UM4C (MITC4+) shell element
!
!     flat elements: strains with the MITC4+ assumed membrane B
!     (um4_Bm), ANS shear (um4_Bs_ANS) and the discrete Kirchhoff
!     bending B (us4_Bbi) of the element stiffness formulation;
!     warped (curved) elements: covariant strains of the warped
!     kernel (um4w_sub.f) evaluated with the averaged nodal
!     directors and transformed to the local orthonormal frame at
!     each Gauss point, so the stresses are consistent with the
!     stiffness actually used by the element
!
      subroutine resultsmech_um4(co,kon,ipkon,lakon,ne,v,
     &     stx,elcon,nelcon,rhcon,nrhcon,alcon,nalcon,alzero,
     &     ielmat,ielorien,norien,orab,ntmat_,t0,t1,ithermal,prestr,
     &     iprestr,eme,iperturb,fn,iout,qa,vold,nmethod,
     &     veold,dtime,time,ttime,plicon,nplicon,plkcon,nplkcon,
     &     xstateini,xstiff,xstate,npmat_,matname,mi,ielas,icmd,
     &     ncmat_,nstate_,stiini,vini,ener,eei,enerini,istep,iinc,
     &     reltime,calcul_fn,calcul_qa,calcul_cauchy,nener,
     &     ikin,nal,ne0,thicke,emeini,i,ielprop,prop,t0g,t1g)
!
      implicit none
!
      logical warped,mitcmem
!
      character*8 lakon(*)
      character*80 amat,matname(*)
!
      integer um4pl_active
      integer mi(*),kon(*),ipkon(*),nelcon(2,*),nrhcon(*),
     &     nalcon(*),norien,iprestr,ntmat_,
     &     ielmat(mi(3),*),ielorien(mi(3),*),
     &     ithermal(*),iout,nmethod,kode,imat,iorien,ielas,ne,
     &     istiff,ncmat_,nstate_,ikin,ielprop(*),nener,
     &     nplicon(0:ntmat_,*),nplkcon(0:ntmat_,*),npmat_,
     &     calcul_fn,calcul_cauchy,calcul_qa,
     &     indexe,nope,node,jjj,ii,k,kk,i1,konl(4),
     &     icmd,ihyper,nal,ne0,istep,iinc,i,iperturb(*),
     &     j,n,l,m1,m2,mattyp
!
      intent(in) co,kon,ipkon,lakon,ne,v,elcon,nelcon,rhcon,
     &     nrhcon,alcon,nalcon,alzero,ielmat,ielorien,norien,orab,
     &     ntmat_,t0,t1,ithermal,prestr,iprestr,iperturb,iout,
     &     vold,nmethod,veold,dtime,time,ttime,plicon,nplicon,
     &     plkcon,nplkcon,xstateini,npmat_,matname,mi,ielas,
     &     icmd,ncmat_,nstate_,stiini,vini,enerini,nener,ikin,
     &     thicke,emeini,i,ielprop,prop,t0g,t1g,
     &     calcul_fn,calcul_qa,calcul_cauchy
!
!     xstate is inout: the UM5 flow-theory stress update writes the
!     updated per-point state (start-of-increment state is xstateini)
      intent(inout) xstate
!
      real*8 co(3,*),v(0:mi(2),*),stiini(6,mi(1),*),
     &     stx(6,mi(1),*),stre(6),prop(*),
     &     elcon(0:ncmat_,ntmat_,*),rhcon(0:1,ntmat_,*),
     &     alcon(0:6,ntmat_,*),vini(0:mi(2),*),
     &     alzero(*),orab(7,*),stiff(21),rho,fn(0:mi(2),*),
     &     q(0:mi(2),4),t0(*),t1(*),prestr(6,mi(1),*),
     &     eme(6,mi(1),*),vold(0:mi(2),*),elconloc(ncmat_),
     &     eth(6),coords(3),ener(2,mi(1),*),eei(6,mi(1),*),
     &     enerini(2,mi(1),*),veold(0:mi(2),*),e,un,qa(*),
     &     t0l,t1l,dtime,time,ttime,reltime,
     &     plicon(0:2*npmat_,ntmat_,*),plkcon(0:2*npmat_,ntmat_,*),
     &     xstiff(27,mi(1),*),xstate(nstate_,mi(1),*),
     &     plconloc(802),xstateini(nstate_,mi(1),*),
     &     thicke(mi(3),*),emeini(6,mi(1),*),
     &     t0g(2,*),t1g(2,*),beta(6),pgauss(3),tt
!
      real*8 stini(4,20),stnew(4,20),sto(4),stdummy(4)
      integer ll,jj,kt
      integer kmap(4),lmap(3)
      real*8 xg(4,3),x(4,3),vl(0:mi(2),4),tm(3,3),
     &     tmg(24,24),ushell(24),ueg(24),h,dett,dettt,
     &     g_p(4,3),gpthick(3,2),aa,ti,ri,si,
     &     Nrs(4),dNr(4),dNs(4),Jm(2,2),invJm(2,2),detJm,detinvJm,
     &     dNx(4),dNy(4),Qin(3,3),Qs(2,2),Qinavg(3,3),Qsavg(2,2),
     &     bm(3,24),bb(3,24),bs(2,24),
     &     Dm(3,3),Db(3,3),Ds(2,2),
     &     Emem(3),Ebend(3),Eshear(2),Emb(3),Smf(3),tau(2),
     &     alp(3),Ethm(3),Ethf(3),temp_grad,temp_grad0,
     &     ftherm(24),Kshell(24,24),Kmem(24,24),Kb(24,24),Ks(24,24),
     &     kdmax,fintg(24),fintg2(24),fngp(3,4),wmax,zres,
     &     ET(3,12,4),gam(4),Qm(3,3),ETpl(3,12,4),gampl(4),
     &     Vnpl(4,3),ushpl(24),
     &     xg0(4,3),xgd(4,3),vl6(6,4),r0(3,3,4),uloc(24),yloc(4,3),
     &     Vn(4,3),g1(3),g2(3),c(3),nrm(3),e1l(3),e2l(3),e3l(3),
     &     Aq(3,3),Bq(3,3),Ainv(3,3),det,dd,tk,
     &     Eab12(3,12),EmemW(3,24),Eb1(3,24),Eb2(3,24),Bsw(2,24),
     &     Tmq(3,3),cov(3),epsloc(3),qa1,qa2,qa3,
     &     ga1,ga2,gb1,gb2
!
!     gauss points 2x2
!
      g_p(1,1)=-0.577350269189626d0
      g_p(2,1)=+0.577350269189626d0
      g_p(3,1)=+0.577350269189626d0
      g_p(4,1)=-0.577350269189626d0
      g_p(1,2)=-0.577350269189626d0
      g_p(2,2)=-0.577350269189626d0
      g_p(3,2)=+0.577350269189626d0
      g_p(4,2)=+0.577350269189626d0
      g_p(1,3)=1.d0
      g_p(2,3)=1.d0
      g_p(3,3)=1.d0
      g_p(4,3)=1.d0
!
      gpthick(1,1)=+1.d0
      gpthick(2,1)= 0.d0
      gpthick(3,1)=-1.d0
      gpthick(1,2)=2.d0/6.d0
      gpthick(2,2)=8.d0/6.d0
      gpthick(3,2)=2.d0/6.d0
!
      nope=4
      indexe=ipkon(i)
c     UM5 output mapping: g_p order -> internal warped gp order and
c     output thickness level -> simpson layer (t=+1,0,-1 -> 5,3,1)
      kmap(1)=1
      kmap(2)=3
      kmap(3)=4
      kmap(4)=2
      lmap(1)=5
      lmap(2)=3
      lmap(3)=1
!
!     properties of the shell section
!
      node=ielprop(i)
      h=prop(node+1)
      dett=h/2.d0
      dettt=h**3/8.d0
      ftherm(:)=0.d0
!
!     material and orientation
!
      imat=ielmat(1,i)
      amat=matname(imat)
!
      if(norien.gt.0) then
        iorien=max(0,ielorien(1,i))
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
      kode=nelcon(1,imat)
!
      if(kode.eq.2.or.kode.eq.-51) then
!       kode = -51: isotropic elastic with *PLASTIC
        mattyp=1
      else
        mattyp=0
      endif
!
!     coordinates and displacements of the element nodes
!
      do k=1,nope
        konl(k)=kon(indexe+k)
        do j=1,3
          xg(k,j)=co(j,konl(k))
          vl(j,k)=v(j,konl(k))
          vl(j+3,k)=v(j+3,konl(k))
        enddo
      enddo
!
!     element frame and local coordinates
!
      call us4_csys(xg,tm,tmg)
      do k=1,4
        do j=1,3
          dd=0.d0
          do l=1,3
            dd=dd+tm(j,l)*xg(k,l)
          enddo
          x(k,j)=dd
        enddo
      enddo
!
!     global dof vector [u1..w4,r1..r4] (warped path) and the
!     local one for the flat path
!
      do k=1,4
        do j=1,6
          ueg(j+(k-1)*6)=vl(j,k)
        enddo
      enddo
!
      do k=1,4
        do j=1,3
          ushell(6*(k-1)+j)=tm(j,1)*vl(1,k)+tm(j,2)*vl(2,k)
     &         +tm(j,3)*vl(3,k)
          ushell(6*(k-1)+3+j)=tm(j,1)*vl(4,k)+tm(j,2)*vl(5,k)
     &         +tm(j,3)*vl(6,k)
        enddo
      enddo
!
!     warp check (same criterion as in e_c3d_um4)
!
      wmax=0.d0
      do k=1,3
        do l=1,4
          if(dabs(x(l,k)).gt.wmax) wmax=dabs(x(l,k))
        enddo
      enddo
      zres=0.d0
      do l=1,4
        if(dabs(x(l,3)).gt.zres) zres=dabs(x(l,3))
      enddo
      warped=.false.
      if(wmax.gt.0.d0) then
        if(zres.gt.1.d-4*wmax) warped=.true.
      endif
!
!     NLGEOM: corotational frame from the current configuration
!     (flat, elastic path only); overrides x/tm/tmg with the
!     corotational local frame
!
      if(iperturb(2).eq.1) then
        do k=1,nope
          do j=1,3
            xg0(k,j)=co(j,konl(k))
            xgd(k,j)=xg(k,j)+v(j,konl(k))
          enddo
          do j=1,6
            vl6(j,k)=v(j,konl(k))
          enddo
        enddo
        call cora_setup(xgd,xg0,vl6,nope,r0,0,tm,tmg,x,uloc,yloc)
      endif
!
      mitcmem=.true.
      if(lakon(i)(4:4).eq.'C') mitcmem=.false.
!
!     q contains the nodal forces per element; initialization of q
!
      if((iperturb(1).ge.2).or.((iperturb(1).le.0).and.(iout.lt.1)))
     &     then
        do m1=1,nope
          do m2=0,mi(2)
            q(m2,m1)=fn(m2,konl(m1))
          enddo
        enddo
      endif
!
      Dm(:,:)=0.d0
      Db(:,:)=0.d0
      Ds(:,:)=0.d0
      Qinavg(:,:)=0.d0
      Qsavg(:,:)=0.d0
!
      if(warped) then
!
!       averaged nodal directors (fallback: element-local normals)
!
        call um4w_dirs(xg,konl,Vn)
        if(mitcmem) then
          call um4_center(xg,gam)
          call um4_tri_et(xg,gam,ET)
        endif
      else
        call um4_center(x,gam)
        call um4_tri_et(x,gam,ET)
      endif
!
      pgauss(:)=0.d0
      if(ithermal(1).eq.0) then
        t0l=0.d0
        t1l=0.d0
      endif
!
      do ii=1,3
!
!       material data at this thickness level
!
        ti=gpthick(ii,1)
        aa=ti*h*0.5d0
!
        if(ithermal(1).ne.0) then
          call us4_Ni(0.d0,0.d0,x,Nrs,dNr,dNs,Jm,
     &         invJm,detJm,detinvJm,dNx,dNy)
          temp_grad=t1g(1,1)*Nrs(1)+t1g(1,2)*Nrs(2)
     &         +t1g(1,3)*Nrs(3)+t1g(1,4)*Nrs(4)
          temp_grad0=t0g(1,1)*Nrs(1)+t0g(1,2)*Nrs(2)
     &         +t0g(1,3)*Nrs(3)+t0g(1,4)*Nrs(4)
          t0l=t0(1)*Nrs(1)+t0(2)*Nrs(2)
     &         +t0(3)*Nrs(3)+t0(4)*Nrs(4)
          t1l=t1(1)*Nrs(1)+t1(2)*Nrs(2)
     &         +t1(3)*Nrs(3)+t1(4)*Nrs(4)
          t0l=t0l+temp_grad0*aa
          t1l=t1l+temp_grad*aa
        endif
!
        if(ithermal(1).eq.0) then
!         non-thermal: take the elastic constants directly from
!         elcon (the first us3_materialdata_me call of the run
!         returns stiff=0, an upstream quirk which is harmless
!         for US45 but would corrupt the UM4 section stiffness)
          e=elcon(1,1,imat)
          un=elcon(2,1,imat)
          rho=rhcon(1,1,imat)
          stiff(1)=e
          stiff(2)=un
          elconloc(1)=e
          elconloc(2)=un
          eth(1)=0.d0
          eth(2)=0.d0
          alp(1)=0.d0
          alp(2)=0.d0
          alp(3)=0.d0
        else
        istiff=0
        call us3_materialdata_me(elcon,nelcon,rhcon,nrhcon,alcon,
     &       nalcon,imat,amat,iorien,pgauss,orab,ntmat_,
     &       stiff,rho,i,ithermal,alzero,mattyp,t0l,t1l,ihyper,
     &       istiff,elconloc,eth,kode,plicon,nplicon,
     &       plkcon,nplkcon,npmat_,plconloc,mi(1),dtime,ii,
     &       xstiff,ncmat_)
        endif
!
        if(mattyp.eq.1) then
          e=stiff(1)
          un=stiff(2)
          alp(1)=eth(1)
          alp(2)=eth(2)
          alp(3)=0.d0
        else
          write(*,*) '*ERROR in resultsmech_um4: only isotropic'
          write(*,*) '       linear elastic material for UM4'
          call exit(201)
        endif
!
        call us3_linel_Qi(e,un,Qin,Qs)
!
        Dm=Dm+Qin*gpthick(ii,2)*dett
        Db=Db+Qin*(gpthick(ii,1)**2)*gpthick(ii,2)*dettt
        Ds=Ds+Qs*gpthick(ii,2)*dett
        Qinavg=Qinavg+Qin*gpthick(ii,2)
        Qsavg=Qsavg+Qs*gpthick(ii,2)
!
        kode=2
        call linel(kode,mattyp,beta,eme,stre,stiff,elconloc,
     &       iorien,orab,pgauss,ncmat_,nalcon,imat,ithermal,
     &       iperturb)
!
        do m1=1,21
          xstiff(m1,ii,i)=stiff(m1)
        enddo
!
        do k=1,4
          jjj=k+(ii-1)*4
          ri=g_p(k,1)
          si=g_p(k,2)
!
          if(.not.warped) then
!
!           flat path: MITC4+ membrane B, DK bending B, ANS shear B
!
            call us4_Ni(ri,si,x,Nrs,dNr,dNs,Jm,
     &           invJm,detJm,detinvJm,dNx,dNy)
            call um4_Bm(x,ET,ri,si,bm)
            call us4_Bbi(dNx,dNy,bb)
            call um4_Bs_ANS(ri,si,x,bs)
!
            Emem(1:3)=matmul(bm,ushell)
            Ebend(1:3)=matmul(bb,ushell)*aa
            Eshear(1:2)=matmul(bs,ushell)
            do kk=1,3
              Emb(kk)=Emem(kk)+Ebend(kk)
            enddo
!
            if(ithermal(1).ne.0) then
              Ethm=alp*(t1l-t0l)
              Ethf=alp*(temp_grad-temp_grad0)*aa
              Emb=Emb-(Ethf+Ethm)
            endif
!
            if(um4pl_active(nplicon,ntmat_,npmat_,imat).eq.1) then
              epsloc(1)=Emb(1)
              epsloc(2)=Emb(2)
              epsloc(3)=Emb(3)
              if(lakon(i)(2:3).eq.'M5') then
                kt=(k-1)*5+lmap(ii)
                do jj=1,4
                  sto(jj)=xstate(jj,kt,i)
                enddo
                call um4pl_flow_eps(epsloc,sto,E,un,plicon,nplicon,
     &               npmat_,ntmat_,imat,Smf,Qm,stdummy)
              else
                call um4pl_eps(epsloc,E,un,plicon,nplicon,npmat_,
     &             ntmat_,imat,Smf,Qm)
              endif
            else
              Smf=matmul(Qin,Emb)
            endif
            tau=matmul(Qs,Eshear)
!
          else
!
!           warped path: covariant strains, local orthonormal frame
!
            call um4w_shp(ri,si,Nrs,dNr,dNs)
            do kk=1,3
              g1(kk)=0.d0
              g2(kk)=0.d0
              do l=1,4
                g1(kk)=g1(kk)+dNr(l)*xg(l,kk)
                g2(kk)=g2(kk)+dNs(l)*xg(l,kk)
              enddo
            enddo
            call um4_cross(g1,g2,c)
            det=dsqrt(c(1)*c(1)+c(2)*c(2)+c(3)*c(3))
            do kk=1,3
              nrm(kk)=c(kk)/det
              e3l(kk)=nrm(kk)
            enddo
            dd=dsqrt(g1(1)*g1(1)+g1(2)*g1(2)+g1(3)*g1(3))
            do kk=1,3
              e1l(kk)=g1(kk)/dd
            enddo
            call um4_cross(e3l,e1l,c)
            do kk=1,3
              e2l(kk)=c(kk)
            enddo
!
            do kk=1,3
              Aq(kk,1)=g1(kk)
              Aq(kk,2)=g2(kk)
              Aq(kk,3)=nrm(kk)
            enddo
            do kk=1,3
              do l=1,3
                Bq(kk,l)=Aq(l,kk)
              enddo
            enddo
            call um4_inv3(Bq,Ainv,det)
!
            ga1=Ainv(1,1)*e1l(1)+Ainv(2,1)*e1l(2)+Ainv(3,1)*e1l(3)
            ga2=Ainv(1,2)*e1l(1)+Ainv(2,2)*e1l(2)+Ainv(3,2)*e1l(3)
            gb1=Ainv(1,1)*e2l(1)+Ainv(2,1)*e2l(2)+Ainv(3,1)*e2l(3)
            gb2=Ainv(1,2)*e2l(1)+Ainv(2,2)*e2l(2)+Ainv(3,2)*e2l(3)
            Tmq(1,1)=ga1*ga1
            Tmq(1,2)=2.d0*ga1*ga2
            Tmq(1,3)=ga2*ga2
            Tmq(2,1)=gb1*gb1
            Tmq(2,2)=2.d0*gb1*gb2
            Tmq(2,3)=gb2*gb2
            Tmq(3,1)=2.d0*ga1*gb1
            Tmq(3,2)=2.d0*(ga1*gb2+ga2*gb1)
            Tmq(3,3)=2.d0*ga2*gb2
!
!           membrane covariant coefficients on the translations
!
            if(mitcmem) then
              do kk=1,3
                do n=1,12
                  Eab12(kk,n)=0.25d0*(ET(kk,n,1)+ET(kk,n,2)
     &                 +ET(kk,n,3)+ET(kk,n,4))
     &                 +0.5d0*(ET(kk,n,4)-ET(kk,n,3))*ri
     &                 +0.5d0*(ET(kk,n,2)-ET(kk,n,1))*si
                enddo
              enddo
            else
              call um4w_dmem(g1,g2,dNr,dNs,Eab12)
            endif
            do kk=1,3
              do n=1,24
                EmemW(kk,n)=0.d0
              enddo
            enddo
            do l=1,4
              do kk=1,3
                EmemW(1,6*(l-1)+kk)=Eab12(1,3*(l-1)+kk)
                EmemW(2,6*(l-1)+kk)=Eab12(2,3*(l-1)+kk)
                EmemW(3,6*(l-1)+kk)=Eab12(3,3*(l-1)+kk)
              enddo
            enddo
!
!           bending coefficients and transverse shear
!
            call um4w_dbend(Nrs,dNr,dNs,Vn,g1,g2,h,Eb1,Eb2)
            call um4w_shear(xg,Vn,h,ri,si,Bsw)
!
            tk=ti
            qa1=0.d0
            qa2=0.d0
            qa3=0.d0
            do n=1,24
              qa1=qa1+(EmemW(1,n)+tk*Eb1(1,n)+tk*tk*Eb2(1,n))
     &             *ueg(n)
              qa2=qa2+(EmemW(2,n)+tk*Eb1(2,n)+tk*tk*Eb2(2,n))
     &             *ueg(n)
              qa3=qa3+(EmemW(3,n)+tk*Eb1(3,n)+tk*tk*Eb2(3,n))
     &             *ueg(n)
            enddo
            cov(1)=qa1
            cov(2)=qa2
            cov(3)=qa3
!
!           covariant -> local cartesian strain components
!
            do kk=1,3
              epsloc(kk)=Tmq(kk,1)*cov(1)+Tmq(kk,2)*cov(2)
     &             +Tmq(kk,3)*cov(3)
            enddo
!
            if(ithermal(1).ne.0) then
              Ethm=alp*(t1l-t0l)
              Ethf=alp*(temp_grad-temp_grad0)*aa
              do kk=1,3
                epsloc(kk)=epsloc(kk)-(Ethf(kk)+Ethm(kk))
              enddo
            endif
!
            if(um4pl_active(nplicon,ntmat_,npmat_,imat).eq.1) then
              if(lakon(i)(2:3).eq.'M5') then
                kt=(kmap(k)-1)*5+lmap(ii)
                do jj=1,4
                  sto(jj)=xstate(jj,kt,i)
                enddo
                call um4pl_flow_eps(epsloc,sto,E,un,plicon,nplicon,
     &               npmat_,ntmat_,imat,Smf,Qm,stdummy)
              else
                call um4pl_eps(epsloc,E,un,plicon,nplicon,npmat_,
     &             ntmat_,imat,Smf,Qm)
              endif
            else
              Smf=matmul(Qin,epsloc)
            endif
            Eshear=matmul(Bsw,ueg)
            tau=matmul(Qs,Eshear)
!
            Emb(1)=epsloc(1)
            Emb(2)=epsloc(2)
            Emb(3)=epsloc(3)
!
          endif
!
!         total strain output
!
          if(iout.gt.0) then
            eei(1,jjj,i)=Emb(1)
            eei(2,jjj,i)=Emb(2)
            eei(3,jjj,i)=0.d0
            eei(4,jjj,i)=Emb(3)
            eei(5,jjj,i)=Eshear(2)
            eei(6,jjj,i)=Eshear(1)
          endif
!
!         mechanical strains
!
          eme(1,jjj,i)=Emb(1)
          eme(2,jjj,i)=Emb(2)
          eme(3,jjj,i)=0.d0
          eme(4,jjj,i)=Emb(3)
          eme(5,jjj,i)=Eshear(2)
          eme(6,jjj,i)=Eshear(1)
!
!         stresses (local in-plane frame)
!
          stx(1,jjj,i)=Smf(1)
          stx(2,jjj,i)=Smf(2)
          stx(3,jjj,i)=0.d0
          stx(4,jjj,i)=Smf(3)
          stx(5,jjj,i)=tau(1)
          stx(6,jjj,i)=tau(2)
!
        enddo
      enddo
!
!     thermal forces (flat path only)
!
      if(ithermal(1).ne.0.and.
     &     um4pl_active(nplicon,ntmat_,npmat_,imat).eq.1) then
        write(*,*) '*ERROR in resultsmech_um4: thermal loading'
        write(*,*) '       not supported with plasticity for UM4'
        call exit(201)
      endif
!
      if(ithermal(1).ne.0) then
        if(warped) then
          write(*,*) '*ERROR in resultsmech_um4: thermal loading'
          write(*,*) '       not supported for warped elements'
          call exit(201)
        endif
        do ii=1,3
          do k=1,4
            ri=g_p(k,1)
            si=g_p(k,2)
            call us4_Ni(ri,si,x,Nrs,dNr,dNs,Jm,
     &           invJm,detJm,detinvJm,dNx,dNy)
            call um4_Bm(x,ET,ri,si,bm)
            call us4_Bbi(dNx,dNy,bb)
            ftherm=ftherm-matmul(matmul(transpose(bm),Qin),alp)
     &           *(t1l-t0l)*gpthick(ii,2)*dett*detJm
            ftherm=ftherm-matmul(matmul(transpose(bb),Qin),alp)*
     &           (temp_grad-temp_grad0)*(gpthick(ii,1)**2)
     &           *dettt*gpthick(ii,2)*detJm
          enddo
        enddo
        ftherm=matmul(transpose(tmg),ftherm)
        do k=1,nope
          do j=1,3
            fn(j,konl(k))=fn(j,konl(k))+ftherm(j+(k-1)*6)
            fn(j+3,konl(k))=fn(j+3,konl(k))
     &           +ftherm(j+3+(k-1)*6)
          enddo
        enddo
      endif
!
!     internal forces based on displacements
!
      if(calcul_fn.eq.1) then
!
!       UM5: incremental (flow-theory) internal forces; the state is
!       read from xstateini and the updated one written to xstate
!
        if((lakon(i)(2:3).eq.'M5').and.
     &       (um4pl_active(nplicon,ntmat_,npmat_,imat).eq.1)) then
          if(nstate_.lt.4.or.mi(1).lt.20) then
            write(*,*) '*ERROR in resultsmech_um4: UM5 needs state:'
            write(*,*) '       *DEPVAR 4 and INTEGRATIONPOINTS=20'
            call exit(201)
          endif
          do j=1,4
            do ll=1,20
              stini(j,ll)=xstateini(j,ll,i)
            enddo
          enddo
          if(warped) then
            E=elcon(1,1,imat)
            un=elcon(2,1,imat)
            if(iperturb(2).eq.1) then
!             NLGEOM warped: projected warped plastic fint (wrapper)
              call um4plflow_fintgN_warped_cora(xgd,xg0,vl6,r0,nope,
     &             konl,x,h,Qs,mitcmem,E,un,plicon,nplicon,npmat_,
     &             ntmat_,imat,stini,fintg,stnew)
            else
              call um4w_dirs(xg,konl,Vnpl)
              call um4plflow_fintg_warped(xg,Vnpl,h,ueg,E,un,Qs,
     &             mitcmem,plicon,nplicon,npmat_,ntmat_,imat,stini,
     &             fintg,stnew)
            endif
          else
            if(iperturb(2).eq.1) then
!             NLGEOM flat: local displacements are the corotational
!             ones uloc (relative rotations); the layered plastic
!             fint uses the Green-Lagrange membrane strain and is
!             projected with P together with the geometric term
!             built from the membrane resultants fngp
              do k=1,24
                ushpl(k)=uloc(k)
              enddo
            else
              do k=1,4
                do j=1,3
                  ushpl(6*(k-1)+j)=tm(j,1)*vl(1,k)
     &                 +tm(j,2)*vl(2,k)+tm(j,3)*vl(3,k)
                  ushpl(6*(k-1)+3+j)=tm(j,1)*vl(4,k)
     &                 +tm(j,2)*vl(5,k)+tm(j,3)*vl(6,k)
                enddo
              enddo
            endif
            call um4_center(x,gampl)
            call um4_tri_et(x,gampl,ETpl)
            E=elcon(1,1,imat)
            un=elcon(2,1,imat)
            call um4plflow_Kf(x,ETpl,h,ushpl,E,un,plicon,nplicon,
     &           npmat_,ntmat_,imat,stini,Kshell)
            call um4_Ks(x,Ds,Ks)
            Kshell=Kshell+Ks
            if(iperturb(2).eq.1) then
!             NLGEOM: drilling scale from the ELASTIC membrane+shear
!             stiffness (the plastic tangent diagonal collapses at
!             yield; too small a penalty lets the rotation dofs
!             limit-cycle, cf. Raasch-hook penalty sensitivity)
              call um4_Km(x,Dm,Kmem)
              kdmax=0.d0
              do k=1,24
                if(kdmax.lt.dabs(Kmem(k,k)+Ks(k,k)))
     &             kdmax=dabs(Kmem(k,k)+Ks(k,k))
              enddo
            else
              kdmax=0.d0
              do k=1,24
                if(kdmax.lt.dabs(Kshell(k,k)))
     &             kdmax=dabs(Kshell(k,k))
              enddo
            endif
            if(iperturb(2).eq.1) then
              call um4plflow_fintg_cora(xgd,xg0,vl6,r0,nope,x,ETpl,
     &             h,Ds,kdmax,E,un,plicon,nplicon,npmat_,ntmat_,
     &             imat,stini,fintg,stnew)
            else
              call um4plflow_fintg_flat(x,ETpl,h,ushpl,E,un,plicon,
     &             nplicon,npmat_,ntmat_,imat,stini,fintg,stnew)
              fintg=fintg+matmul(Ks,ushpl)
              fintg(6)=fintg(6)+kdmax/10000.d0*ushpl(6)
              fintg(12)=fintg(12)+kdmax/10000.d0*ushpl(12)
              fintg(18)=fintg(18)+kdmax/10000.d0*ushpl(18)
              fintg(24)=fintg(24)+kdmax/10000.d0*ushpl(24)
              fintg=matmul(transpose(tmg),fintg)
            endif
          endif
          do j=1,4
            do ll=1,20
              xstate(j,ll,i)=stnew(j,ll)
            enddo
          enddo
        else
!
        if(um4pl_active(nplicon,ntmat_,npmat_,imat).eq.1) then
          if(warped) then
            E=elcon(1,1,imat)
            un=elcon(2,1,imat)
            if(iperturb(2).eq.1) then
!             NLGEOM warped: projected warped plastic fint (wrapper)
              call um4pl_fintgN_warped_cora(xgd,xg0,vl6,r0,nope,konl,
     &             x,h,Qs,mitcmem,E,un,plicon,nplicon,npmat_,ntmat_,
     &             imat,fintg)
            else
              call um4w_dirs(xg,konl,Vnpl)
              call um4pl_fintg_warped(xg,Vnpl,h,ueg,E,un,Qs,mitcmem,
     &             plicon,nplicon,npmat_,ntmat_,imat,fintg)
            endif
          endif
          if(.not.warped) then
            if(iperturb(2).eq.1) then
!             NLGEOM flat: local displacements are the corotational
!             ones uloc (relative rotations); the layered plastic
!             fint uses the Green-Lagrange membrane strain and is
!             projected with P together with the geometric term
!             built from the membrane resultants fngp
              do k=1,24
                ushpl(k)=uloc(k)
              enddo
            else
              do k=1,4
                do j=1,3
                  ushpl(6*(k-1)+j)=tm(j,1)*vl(1,k)
     &                 +tm(j,2)*vl(2,k)+tm(j,3)*vl(3,k)
                  ushpl(6*(k-1)+3+j)=tm(j,1)*vl(4,k)
     &                 +tm(j,2)*vl(5,k)+tm(j,3)*vl(6,k)
                enddo
              enddo
            endif
            call um4_center(x,gampl)
            call um4_tri_et(x,gampl,ETpl)
            call um4pl_Kf(x,ETpl,h,ushpl,E,un,plicon,nplicon,
     &           npmat_,ntmat_,imat,Kshell)
            call um4_Ks(x,Ds,Ks)
            Kshell=Kshell+Ks
            if(iperturb(2).eq.1) then
              call um4_Km(x,Dm,Kmem)
              kdmax=0.d0
              do k=1,24
                if(kdmax.lt.dabs(Kmem(k,k)+Ks(k,k)))
     &             kdmax=dabs(Kmem(k,k)+Ks(k,k))
              enddo
            else
              kdmax=0.d0
              do k=1,24
                if(kdmax.lt.dabs(Kshell(k,k)))
     &             kdmax=dabs(Kshell(k,k))
              enddo
            endif
!           true internal force: layered integral of B^T sigma
!           (membrane+bending, plastic) plus elastic shear and
!           drilling penalty; not the tangent K times u
            if(iperturb(2).eq.1) then
              call um4pl_fintg_cora(xgd,xg0,vl6,r0,nope,x,ETpl,h,
     &             Ds,kdmax,E,un,plicon,nplicon,npmat_,ntmat_,imat,
     &             fintg)
            else
              call um4pl_fintg_flat(x,ETpl,h,ushpl,E,un,plicon,
     &             nplicon,npmat_,ntmat_,imat,fintg)
              fintg=fintg+matmul(Ks,ushpl)
              fintg(6)=fintg(6)+kdmax/10000.d0*ushpl(6)
              fintg(12)=fintg(12)+kdmax/10000.d0*ushpl(12)
              fintg(18)=fintg(18)+kdmax/10000.d0*ushpl(18)
              fintg(24)=fintg(24)+kdmax/10000.d0*ushpl(24)
              fintg=matmul(transpose(tmg),fintg)
            endif
          endif
        elseif(warped) then
          Qinavg=0.5d0*Qinavg
          Qsavg=0.5d0*Qsavg
          if(iperturb(2).eq.1) then
!           NLGEOM warped: covariant stiffness on the reference
!           geometry in the corotational local frame; corotational
!           internal force
            call um4w_rotxnav(tm,1)
            call um4w_shell(x,h,Qinavg,Qsavg,mitcmem,Kshell,konl)
            call um4w_rotxnav(tm,0)
            call cora_fint(xgd,xg0,vl6,nope,r0,0,Kshell,Dm,fintg)
          else
            call um4w_shell(xg,h,Qinavg,Qsavg,mitcmem,Kshell,konl)
            fintg=matmul(Kshell,ueg)
          endif
        else
          call us4_Kb(x,Db,Kb)
          call um4_Ks(x,Ds,Ks)
          call um4_Km(x,Dm,Kmem)
          Kshell=Kmem+Kb+Ks
          kdmax=0.d0
          do k=1,24
            if(kdmax.lt.dabs(Kshell(k,k))) kdmax=dabs(Kshell(k,k))
          enddo
          Kshell(6,6)=kdmax/10000.d0
          Kshell(12,12)=kdmax/10000.d0
          Kshell(18,18)=kdmax/10000.d0
          Kshell(24,24)=kdmax/10000.d0
          if(iperturb(2).eq.1) then
            call cora_fint(xgd,xg0,vl6,nope,r0,0,Kshell,Dm,fintg)
          else
            Kshell=matmul(matmul(transpose(tmg),Kshell),tmg)
            fintg=matmul(Kshell,ueg)
          endif
        endif
        endif
!
        do k=1,nope
          do j=1,3
            fn(j,konl(k))=fn(j,konl(k))+fintg(j+(k-1)*6)
            fn(j+3,konl(k))=fn(j+3,konl(k))+fintg(j+3+(k-1)*6)
          enddo
        enddo
      endif
!
!     contribution to the mean residual
!
      if(calcul_qa.eq.1) then
        do m1=1,nope
          do m2=1,3
            qa(1)=qa(1)+dabs(fn(m2,konl(m1))-q(m2,m1))
          enddo
        enddo
        nal=nal+3*nope
      endif
!
      return
      end
