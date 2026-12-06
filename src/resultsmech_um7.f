!
!     CalculiX - A 3-dimensional finite element program
!              Copyright (C) 1998-2019 Guido Dhondt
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
!     internal forces of the UM7 continuum-shell user element
!     (8-node hex, 3 dofs per node): layered 3D J2 flow update
!     from xstateini, updated state written to xstate. Per-point
!     stress/strain (sig20/eps20) are extrapolated to the nodes by
!     extrapolate_um67 and stored in stx/eei.
!
      subroutine resultsmech_um7(co,kon,ipkon,lakon,ne,v,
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
      character*8 lakon(*)
      character*80 matname(*)
!
      integer um4pl_active
      integer mi(*),kon(*),ipkon(*),nelcon(2,*),nrhcon(*),
     &     nalcon(*),norien,iprestr,ntmat_,
     &     ielmat(mi(3),*),ielorien(mi(3),*),
     &     ithermal(*),iout,nmethod,imat,ielas,ne,
     &     ncmat_,nstate_,ikin,ielprop(*),nener,
     &     nplicon(0:ntmat_,*),nplkcon(0:ntmat_,*),npmat_,
     &     calcul_fn,calcul_cauchy,calcul_qa,
     &     indexe,nope,konl(8),k,i,j,ll,m1,m2,
     &     icmd,nal,ne0,istep,iinc,iperturb(*)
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
!     xstate is inout: the UM7 flow-theory stress update writes the
!     updated per-point state (start-of-increment state is xstateini)
      intent(inout) xstate,fn
!
      real*8 co(3,*),v(0:mi(2),*),stiini(6,mi(1),*),
     &     stx(6,mi(1),*),prop(*),
     &     elcon(0:ncmat_,ntmat_,*),rhcon(0:1,ntmat_,*),
     &     alcon(0:6,ntmat_,*),vini(0:mi(2),*),
     &     alzero(*),orab(7,*),fn(0:mi(2),*),
     &     q(0:mi(2),8),t0(*),t1(*),prestr(6,mi(1),*),
     &     eme(6,mi(1),*),vold(0:mi(2),*),
     &     ener(2,mi(1),*),eei(6,mi(1),*),
     &     enerini(2,mi(1),*),veold(0:mi(2),*),E,un,qa(*),
     &     dtime,time,ttime,reltime,
     &     plicon(0:2*npmat_,ntmat_,*),plkcon(0:2*npmat_,ntmat_,*),
     &     xstiff(27,mi(1),*),xstate(nstate_,mi(1),*),
     &     xstateini(nstate_,mi(1),*),
     &     thicke(mi(3),*),emeini(6,mi(1),*),
     &     t0g(2,*),t1g(2,*)
!
      real*8 stini(7,20),stnew(7,20),Xg(8,3),ueg(24),fintg(24)
      real*8 sig20(6,20),eps20(6,20)
!
      indexe=ipkon(i)
      nope=8
      do k=1,nope
        konl(k)=kon(indexe+k)
      enddo
      imat=ielmat(1,i)
      E=elcon(1,1,imat)
      un=elcon(2,1,imat)
!
      do k=1,8
        do j=1,3
          Xg(k,j)=co(j,konl(k))
!     NLGEOM: current configuration (e_c3d convention q = xl + voldl)
          if((iperturb(1).eq.1).or.(iperturb(2).eq.1)) then
            Xg(k,j)=Xg(k,j)+vold(j,konl(k))
          endif
          ueg(j+3*(k-1))=v(j,konl(k))
        enddo
      enddo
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
!     internal forces based on displacements
!
!     without an active *PLASTIC card xstateini may be a dummy
!     (null) pointer: do not access it; stini stays zero, which is
!     irrelevant for the elastic path of um6_flow_eps
      if(um4pl_active(nplicon,ntmat_,npmat_,imat).eq.1) then
        do j=1,7
          do ll=1,20
            stini(j,ll)=xstateini(j,ll,i)
          enddo
        enddo
      else
        do j=1,7
          do ll=1,20
            stini(j,ll)=0.d0
          enddo
        enddo
      endif
      if(um4pl_active(nplicon,ntmat_,npmat_,imat).eq.1) then
        if(nstate_.lt.7.or.mi(1).lt.20) then
          write(*,*) '*ERROR in resultsmech_um7: UM7 needs state:'
          write(*,*) '       *DEPVAR 7 and INTEGRATIONPOINTS=20'
          call exit(201)
        endif
        call um7_fint(Xg,ueg,E,un,plicon,nplicon,npmat_,
     &       ntmat_,imat,1,stini,fintg,stnew,sig20,eps20)
      else
        call um7_fint(Xg,ueg,E,un,plicon,nplicon,npmat_,
     &       ntmat_,imat,0,stini,fintg,stnew,sig20,eps20)
      endif
!
!     element stress/strain output at the integration points
!     (extrapolated to the nodes in extrapolate_um67); only when
!     output is requested (iout>0): stx/eei may be dummy pointers
!     during the internal-force call
!
      if(iout.gt.0) then
        do ll=1,20
          do k=1,6
            stx(k,ll,i)=sig20(k,ll)
            eei(k,ll,i)=eps20(k,ll)
          enddo
        enddo
      endif
!
!     internal forces based on displacements
!
      if(calcul_fn.eq.1) then
        if(um4pl_active(nplicon,ntmat_,npmat_,imat).eq.1) then
          do j=1,7
            do ll=1,20
              xstate(j,ll,i)=stnew(j,ll)
            enddo
          enddo
        endif
        do k=1,nope
          do j=1,3
            fn(j,konl(k))=fn(j,konl(k))+fintg(j+3*(k-1))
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
