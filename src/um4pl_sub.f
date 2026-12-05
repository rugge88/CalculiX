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
!     J2 elastoplasticity for the UM4/UM4C shell element
!     (total-strain / deformation-theory formulation, layered
!     through the thickness, plane stress)
!
!     The user-element stiffness path in CalculiX does not carry
!     state variables (xstate), so an incremental (flow-theory)
!     return mapping cannot be used. Instead a Hencky-type
!     total-strain formulation is used: at every call the layer
!     stress is obtained by a radial return of the elastic trial
!     stress (proportional loading); for monotonic proportional
!     loading this coincides with the incremental J2 theory.
!     Unloading/cyclic loading is NOT represented.
!
!     The hardening curve is the *PLASTIC card of the material:
!     plicon(2*j-1, 1, imat) = sigma_y, plicon(2*j, 1, imat) =
!     eps_pl (CalculiX *PLASTIC order: sigma first), nplicon(1,
!     imat) = number of points (first temperature level only).
!     Transverse shear is kept elastic.
!
!     active flag: is plasticity defined for this material?
      integer function um4pl_active(nplicon,ntmat_,npmat_,imat)
      implicit none
      integer ntmat_,npmat_,imat,nplicon(0:ntmat_,*)
      um4pl_active=0
!     npmat_ = 0: no *PLASTIC card anywhere, plicon/nplicon are
!     dummy fields and must not be accessed
      if(npmat_.le.0) return
      if(nplicon(1,imat).gt.0) um4pl_active=1
      return
      end
!
!     yield stress at accumulated plastic strain epspl
!     (piecewise linear *PLASTIC curve)
      subroutine um4pl_yval(plicon,nplicon,npmat_,ntmat_,imat,epspl,
     &     sy,slope)
      implicit none
      integer nplicon(0:ntmat_,*),imat,npmat_,ntmat_,npts,j
      real*8 plicon(0:2*npmat_,ntmat_,*),epspl,sy,slope,e1,s1,e2,s2
!     curve points: (eps_pl_j, sigma_y_j) =
!     (plicon(2*j,1,imat), plicon(2*j-1,1,imat))
      npts=nplicon(1,imat)
      if(npts.le.0) then
        sy=0.d0
        slope=0.d0
        return
      endif
      e1=plicon(2,1,imat)
      s1=plicon(1,1,imat)
      if(npts.eq.1) then
        sy=s1
        slope=0.d0
        return
      endif
      if(epspl.le.e1) then
        sy=s1
        slope=(plicon(3,1,imat)-s1)/(plicon(4,1,imat)-e1)
        return
      endif
      do j=1,npts-1
        e2=plicon(2*j+2,1,imat)
        s2=plicon(2*j+1,1,imat)
        if(epspl.le.e2) then
          slope=(s2-s1)/(e2-e1)
          sy=s1+slope*(epspl-e1)
          return
        endif
        e1=e2
        s1=s2
      enddo
      sy=s1
      slope=0.d0
      return
      end
!
!     plane-stress J2 radial return on total strain
!     eps = [exx, eyy, gxy] (local frame, engineering shear)
!     out: sig = [sxx, syy, txy], consistent tangent Ct(3,3)
!     stress state for a given total strain (plane stress):
!     elastic trial, radial return for deformation theory;
!     returns the plane-stress stress and the elastic trial
!     magnitude qt (0 if elastic: q <= sigma_y0)
      subroutine um4pl_sig(eps,E,un,plicon,nplicon,npmat_,ntmat_,
     &     imat,sig,qt)
      implicit none
      integer nplicon(0:ntmat_,*),imat,npmat_,ntmat_
      real*8 eps(3),E,un,plicon(0:2*npmat_,ntmat_,*)
      real*8 sig(3),qt
      real*8 Ce(3,3),q,c,cq,cl,ch,epspl,sy,slope
      integer i,j,k
!
      do i=1,3
        do j=1,3
          Ce(i,j)=0.d0
        enddo
      enddo
      Ce(1,1)=E/(1.d0-un*un)
      Ce(2,2)=Ce(1,1)
      Ce(1,2)=un*Ce(1,1)
      Ce(2,1)=Ce(1,2)
      Ce(3,3)=0.5d0*(1.d0-un)*Ce(1,1)
!
      do i=1,3
        sig(i)=0.d0
        do j=1,3
          sig(i)=sig(i)+Ce(i,j)*eps(j)
        enddo
      enddo
!
!     equivalent (von Mises) trial stress
      q=dsqrt(sig(1)*sig(1)+sig(2)*sig(2)-sig(1)*sig(2)
     &     +3.d0*sig(3)*sig(3))
!
!     initial yield stress
      call um4pl_yval(plicon,nplicon,npmat_,ntmat_,imat,0.d0,sy,
     &     slope)
      if(q.le.sy.or.q.le.0.d0) then
        qt=0.d0
        return
      endif
      qt=q
!
!     solve c*q = sy(epspl) with epspl = (1-c)*q/E by bisection
!     on c in (0,1] (radial return, exact for deformation theory)
      cl=0.d0
      ch=1.d0
      do k=1,60
        c=0.5d0*(cl+ch)
        cq=c*q
        epspl=(1.d0-c)*q/E
        call um4pl_yval(plicon,nplicon,npmat_,ntmat_,imat,epspl,
     &       sy,slope)
        if(sy.gt.cq) then
          cl=c
        else
          ch=c
        endif
      enddo
      c=0.5d0*(cl+ch)
      do i=1,3
        sig(i)=c*sig(i)
      enddo
      return
      end
!
!     stress and tangent for a given total strain (plane stress).
!     The stress is the exact total-strain (deformation theory)
!     radial return. The tangent is the incremental-theory
!     consistent tangent evaluated at the returned stress:
!     Ct = Ce - (Ce n)(n^T Ce)/(n^T Ce n + H').
!     It is positive semi-definite (robust for Newton even for
!     perfect plasticity, where the exact deformation-theory
!     tangent is singular in the flow direction) and used as a
!     quasi-Newton tangent for the total-strain functional; the
!     equilibrium is governed by the exact B^T sigma internal
!     force, so converged results do not depend on the tangent.
      subroutine um4pl_eps(eps,E,un,plicon,nplicon,npmat_,ntmat_,
     &     imat,sig,Ct)
      implicit none
      integer nplicon(0:ntmat_,*),imat,npmat_,ntmat_
      real*8 eps(3),E,un,plicon(0:2*npmat_,ntmat_,*)
      real*8 sig(3),Ct(3,3)
      real*8 Ce(3,3),qt,epspl,sy,slope,q
      real*8 n1,n2,n3,ndd,b1,b2,b3,dd,gh
      integer i,j
!
      do i=1,3
        do j=1,3
          Ce(i,j)=0.d0
        enddo
      enddo
      Ce(1,1)=E/(1.d0-un*un)
      Ce(2,2)=Ce(1,1)
      Ce(1,2)=un*Ce(1,1)
      Ce(2,1)=Ce(1,2)
      Ce(3,3)=0.5d0*(1.d0-un)*Ce(1,1)
!
      call um4pl_sig(eps,E,un,plicon,nplicon,npmat_,ntmat_,imat,
     &     sig,qt)
      if(qt.le.0.d0) then
        do i=1,3
          do j=1,3
            Ct(i,j)=Ce(i,j)
          enddo
        enddo
        return
      endif
!
!     hardening slope at the returned state
      epspl=(qt-dsqrt(sig(1)*sig(1)+sig(2)*sig(2)-sig(1)*sig(2)
     &     +3.d0*sig(3)*sig(3)))/E
      call um4pl_yval(plicon,nplicon,npmat_,ntmat_,imat,epspl,
     &     sy,slope)
      q=dsqrt(sig(1)*sig(1)+sig(2)*sig(2)-sig(1)*sig(2)
     &     +3.d0*sig(3)*sig(3))
      if(q.le.0.d0) then
        do i=1,3
          do j=1,3
            Ct(i,j)=Ce(i,j)
          enddo
        enddo
        return
      endif
!
!     consistent-type tangent: Ct = Ce - (Ce n)(n^T Ce)/(n^T Ce n + H')
      n1=(2.d0*sig(1)-sig(2))/q
      n2=(2.d0*sig(2)-sig(1))/q
      n3=6.d0*sig(3)/q
      b1=Ce(1,1)*n1+Ce(1,2)*n2+Ce(1,3)*n3
      b2=Ce(2,1)*n1+Ce(2,2)*n2+Ce(2,3)*n3
      b3=Ce(3,1)*n1+Ce(3,2)*n2+Ce(3,3)*n3
      ndd=n1*b1+n2*b2+n3*b3
      if(ndd+slope.le.0.d0) then
        do i=1,3
          do j=1,3
            Ct(i,j)=Ce(i,j)
          enddo
        enddo
        return
      endif
      do i=1,3
        if(i.eq.1) dd=b1
        if(i.eq.2) dd=b2
        if(i.eq.3) dd=b3
        do j=1,3
          if(j.eq.1) gh=b1
          if(j.eq.2) gh=b2
          if(j.eq.3) gh=b3
          Ct(i,j)=Ce(i,j)-dd*gh/(ndd+slope)
        enddo
      enddo
      return
      end
!
!     layered flat stiffness (membrane + bending) with per-layer
!     plastic tangent; returns K(24,24) in the LOCAL frame
      subroutine um4pl_Kf(x,ET,h,ushell,E,un,plicon,nplicon,npmat_,
     &     ntmat_,imat,K)
      implicit none
      integer npmat_,ntmat_,imat
      integer nplicon(0:ntmat_,*)
      real*8 x(4,3),ET(3,12,4),h,ushell(24),E,un
      real*8 plicon(0:2*npmat_,ntmat_,*)
      real*8 K(24,24)
      real*8 Nrs(4),dNr(4),dNs(4),Jm(2,2),invJm(2,2)
      real*8 detJm,detinvJm,dNx(4),dNy(4)
      real*8 bm(3,24),bb(3,24),Bl(3,24),Qm(3,3)
      real*8 epsl(3),sig(3),g_p(4,3),dd,wk
      real*8 tl(5),wl(5)
      integer i,j,kp,l,n,m,kk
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
      tl(1)=-1.d0
      tl(2)=-0.5d0
      tl(3)=0.d0
      tl(4)=+0.5d0
      tl(5)=+1.d0
      wl(1)=1.d0/6.d0
      wl(2)=4.d0/6.d0
      wl(3)=2.d0/6.d0
      wl(4)=4.d0/6.d0
      wl(5)=1.d0/6.d0
!
      K(:,:)=0.d0
!
      do kp=1,4
        call us4_Ni(g_p(kp,1),g_p(kp,2),x,Nrs,dNr,dNs,Jm,
     &       invJm,detJm,detinvJm,dNx,dNy)
        call um4_Bm(x,ET,g_p(kp,1),g_p(kp,2),bm)
        call us4_Bbi(dNx,dNy,bb)
        do l=1,5
          wk=wl(l)*0.5d0*h*detJm
          do i=1,3
            do n=1,24
              Bl(i,n)=bm(i,n)+tl(l)*0.5d0*h*bb(i,n)
            enddo
          enddo
          do i=1,3
            epsl(i)=0.d0
            do n=1,24
              epsl(i)=epsl(i)+Bl(i,n)*ushell(n)
            enddo
          enddo
          call um4pl_eps(epsl,E,un,plicon,nplicon,npmat_,ntmat_,
     &         imat,sig,Qm)
          do n=1,24
            do m=1,24
              dd=0.d0
              do i=1,3
                dd=dd+Bl(i,n)*(Qm(i,1)*Bl(1,m)+Qm(i,2)*Bl(2,m)
     &               +Qm(i,3)*Bl(3,m))
              enddo
              K(n,m)=K(n,m)+wk*dd
            enddo
          enddo
        enddo
      enddo
      return
      end
!
!     layered warped (covariant) stiffness: membrane + bending with
!     per-layer plastic tangent, elastic transverse shear and
!     drilling penalty; returns K(24,24) in the GLOBAL frame
      subroutine um4pl_Kw(X,Vn,h,ueg,E,un,Qs,mitcmem,plicon,nplicon,
     &     npmat_,ntmat_,imat,K)
      implicit none
      integer npmat_,ntmat_,imat
      real*8 X(4,3),Vn(4,3),h,ueg(24),E,un,Qs(2,2)
      real*8 plicon(0:2*npmat_,ntmat_,*)
      integer nplicon(0:ntmat_,*)
      real*8 K(24,24)
      logical mitcmem
      real*8 Nrs(4),dNr(4),dNs(4),g1(3),g2(3),c(3),nrm(3)
      real*8 e1l(3),e2l(3),e3l(3),Aq(3,3),Bq(3,3),Ainv(3,3),det
      real*8 gam(4),ET(3,12,4),Eab12(3,12),EmemW(3,24)
      real*8 Eb1(3,24),Eb2(3,24),Bsw(2,24),Bt(3,24),Qm(3,3)
      real*8 Tm(3,3),epsl(3),sig(3),cov(3),gp(2),dd,detJ2,kdmax
      real*8 ga1,ga2,gb1,gb2,q1,q2,q3,tk,wk
      real*8 tl(5),wl(5)
      integer i,j,kk,l,n,m,ii,jj,it
!
      if(mitcmem) then
        call um4_center(X,gam)
        call um4_tri_et(X,gam,ET)
      endif
!
      tl(1)=-1.d0
      tl(2)=-0.5d0
      tl(3)=0.d0
      tl(4)=+0.5d0
      tl(5)=+1.d0
      wl(1)=1.d0/6.d0
      wl(2)=4.d0/6.d0
      wl(3)=2.d0/6.d0
      wl(4)=4.d0/6.d0
      wl(5)=1.d0/6.d0
!
      gp(1)=-0.577350269189626d0
      gp(2)=+0.577350269189626d0
!
      K(:,:)=0.d0
!
      do ii=1,2
        do jj=1,2
          call um4w_shp(gp(ii),gp(jj),Nrs,dNr,dNs)
          do kk=1,3
            g1(kk)=0.d0
            g2(kk)=0.d0
            do i=1,4
              g1(kk)=g1(kk)+dNr(i)*X(i,kk)
              g2(kk)=g2(kk)+dNs(i)*X(i,kk)
            enddo
          enddo
          call um4_cross(g1,g2,c)
          detJ2=dsqrt(c(1)*c(1)+c(2)*c(2)+c(3)*c(3))
          do kk=1,3
            nrm(kk)=c(kk)/detJ2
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
          Tm(1,1)=ga1*ga1
          Tm(1,2)=2.d0*ga1*ga2
          Tm(1,3)=ga2*ga2
          Tm(2,1)=gb1*gb1
          Tm(2,2)=2.d0*gb1*gb2
          Tm(2,3)=gb2*gb2
          Tm(3,1)=2.d0*ga1*gb1
          Tm(3,2)=2.d0*(ga1*gb2+ga2*gb1)
          Tm(3,3)=2.d0*ga2*gb2
!
          if(mitcmem) then
            do kk=1,3
              do n=1,12
                Eab12(kk,n)=0.25d0*(ET(kk,n,1)+ET(kk,n,2)
     &               +ET(kk,n,3)+ET(kk,n,4))
     &               +0.5d0*(ET(kk,n,4)-ET(kk,n,3))*gp(ii)
     &               +0.5d0*(ET(kk,n,2)-ET(kk,n,1))*gp(jj)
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
          do i=1,4
            do kk=1,3
              EmemW(1,6*(i-1)+kk)=Eab12(1,3*(i-1)+kk)
              EmemW(2,6*(i-1)+kk)=Eab12(2,3*(i-1)+kk)
              EmemW(3,6*(i-1)+kk)=Eab12(3,3*(i-1)+kk)
            enddo
          enddo
!
          call um4w_dbend(Nrs,dNr,dNs,Vn,g1,g2,h,Eb1,Eb2)
          call um4w_shear(X,Vn,h,gp(ii),gp(jj),Bsw)
!
!         layered through-thickness integration
          do it=1,5
            tk=tl(it)
            wk=wl(it)*0.5d0*h*detJ2
            do kk=1,3
              q1=0.d0
              q2=0.d0
              q3=0.d0
              do n=1,24
                q1=q1+(EmemW(1,n)+tk*Eb1(1,n)+tk*tk*Eb2(1,n))
     &               *ueg(n)
                q2=q2+(EmemW(2,n)+tk*Eb1(2,n)+tk*tk*Eb2(2,n))
     &               *ueg(n)
                q3=q3+(EmemW(3,n)+tk*Eb1(3,n)+tk*tk*Eb2(3,n))
     &               *ueg(n)
              enddo
              cov(1)=q1
              cov(2)=q2
              cov(3)=q3
              epsl(kk)=Tm(kk,1)*cov(1)+Tm(kk,2)*cov(2)
     &             +Tm(kk,3)*cov(3)
              do n=1,24
                q1=EmemW(1,n)+tk*Eb1(1,n)+tk*tk*Eb2(1,n)
                q2=EmemW(2,n)+tk*Eb1(2,n)+tk*tk*Eb2(2,n)
                q3=EmemW(3,n)+tk*Eb1(3,n)+tk*tk*Eb2(3,n)
                Bt(kk,n)=Tm(kk,1)*q1+Tm(kk,2)*q2+Tm(kk,3)*q3
              enddo
            enddo
            call um4pl_eps(epsl,E,un,plicon,nplicon,npmat_,ntmat_,
     &           imat,sig,Qm)
            do n=1,24
              do m=1,24
                dd=0.d0
                do kk=1,3
                  dd=dd+Bt(kk,n)*(Qm(kk,1)*Bt(1,m)+Qm(kk,2)
     &                 *Bt(2,m)+Qm(kk,3)*Bt(3,m))
                enddo
                K(n,m)=K(n,m)+wk*dd
              enddo
            enddo
          enddo
!
!         elastic transverse shear
          do n=1,24
            do m=1,24
              dd=Bsw(1,n)*(Qs(1,1)*Bsw(1,m)+Qs(1,2)*Bsw(2,m))
     &            +Bsw(2,n)*(Qs(2,1)*Bsw(1,m)+Qs(2,2)*Bsw(2,m))
              K(n,m)=K(n,m)+dd*h*detJ2
            enddo
          enddo
        enddo
      enddo
!
!     artificial drilling stiffness along the nodal directors
      kdmax=0.d0
      do n=1,24
        if(kdmax.lt.dabs(K(n,n))) kdmax=dabs(K(n,n))
      enddo
      do i=1,4
        do l=1,3
          do kk=1,3
            K(6*(i-1)+3+l,6*(i-1)+3+kk)=
     &           K(6*(i-1)+3+l,6*(i-1)+3+kk)
     &           +kdmax*1.d-2*Vn(i,l)*Vn(i,kk)
          enddo
        enddo
      enddo
      return
      end
!
!     true internal force vector (membrane+bending) for the flat
!     layered elastoplastic shell: fint = sum_gp sum_layers
!     w * (h/2) * detJ * B^T sigma_layer  (shear and drilling are
!     added by the caller, they stay elastic)
      subroutine um4pl_fintg_flat(x,ET,h,ushell,E,un,plicon,nplicon,
     &     npmat_,ntmat_,imat,fint)
      implicit none
      integer npmat_,ntmat_,imat
      integer nplicon(0:ntmat_,*)
      real*8 x(4,3),ET(3,12,4),h,ushell(24),E,un
      real*8 plicon(0:2*npmat_,ntmat_,*)
      real*8 fint(24)
      real*8 Nrs(4),dNr(4),dNs(4),Jm(2,2),invJm(2,2)
      real*8 detJm,detinvJm,dNx(4),dNy(4)
      real*8 bm(3,24),bb(3,24),Bl(3,24),Qm(3,3)
      real*8 epsl(3),sig(3),g_p(4,3),dd,wk
      real*8 tl(5),wl(5)
      integer i,j,kp,l,n,kk
!
      g_p(1,1)=-0.577350269189626d0
      g_p(2,1)=+0.577350269189626d0
      g_p(3,1)=+0.577350269189626d0
      g_p(4,1)=-0.577350269189626d0
      g_p(1,2)=-0.577350269189626d0
      g_p(2,2)=-0.577350269189626d0
      g_p(3,2)=+0.577350269189626d0
      g_p(4,2)=+0.577350269189626d0
!
      tl(1)=-1.d0
      tl(2)=-0.5d0
      tl(3)=0.d0
      tl(4)=+0.5d0
      tl(5)=+1.d0
      wl(1)=1.d0/6.d0
      wl(2)=4.d0/6.d0
      wl(3)=2.d0/6.d0
      wl(4)=4.d0/6.d0
      wl(5)=1.d0/6.d0
!
      fint(:)=0.d0
!
      do kp=1,4
        call us4_Ni(g_p(kp,1),g_p(kp,2),x,Nrs,dNr,dNs,Jm,
     &       invJm,detJm,detinvJm,dNx,dNy)
        call um4_Bm(x,ET,g_p(kp,1),g_p(kp,2),bm)
        call us4_Bbi(dNx,dNy,bb)
        do l=1,5
          wk=wl(l)*0.5d0*h*detJm
          do i=1,3
            do n=1,24
              Bl(i,n)=bm(i,n)+tl(l)*0.5d0*h*bb(i,n)
            enddo
          enddo
          do i=1,3
            epsl(i)=0.d0
            do n=1,24
              epsl(i)=epsl(i)+Bl(i,n)*ushell(n)
            enddo
          enddo
          call um4pl_eps(epsl,E,un,plicon,nplicon,npmat_,ntmat_,
     &         imat,sig,Qm)
          do n=1,24
            dd=0.d0
            do i=1,3
              dd=dd+Bl(i,n)*sig(i)
            enddo
            fint(n)=fint(n)+wk*dd
          enddo
        enddo
      enddo
      return
      end
!
!     true internal force vector for the warped (covariant) layered
!     elastoplastic shell: layered integral of B^T sigma plus elastic
!     transverse shear and the director drilling penalty; the diagonal
!     of the matching tangent is accumulated for the drilling scale
      subroutine um4pl_fintg_warped(X,Vn,h,ueg,E,un,Qs,mitcmem,plicon,
     &     nplicon,npmat_,ntmat_,imat,fint)
      implicit none
      integer npmat_,ntmat_,imat
      real*8 X(4,3),Vn(4,3),h,ueg(24),E,un,Qs(2,2)
      real*8 plicon(0:2*npmat_,ntmat_,*)
      integer nplicon(0:ntmat_,*)
      real*8 fint(24)
      logical mitcmem
      real*8 Nrs(4),dNr(4),dNs(4),g1(3),g2(3),c(3),nrm(3)
      real*8 e1l(3),e2l(3),e3l(3),Aq(3,3),Bq(3,3),Ainv(3,3),det
      real*8 gam(4),ET(3,12,4),Eab12(3,12),EmemW(3,24)
      real*8 Eb1(3,24),Eb2(3,24),Bsw(2,24),Bt(3,24),Qm(3,3)
      real*8 Tm(3,3),epsl(3),sig(3),cov(3),gp(2),dd,detJ2,kdmax
      real*8 ga1,ga2,gb1,gb2,q1,q2,q3,tk,wk,dshear(2),kdiag(24)
      real*8 tl(5),wl(5)
      integer i,j,kk,l,n,m,ii,jj,it
!
      if(mitcmem) then
        call um4_center(X,gam)
        call um4_tri_et(X,gam,ET)
      endif
!
      tl(1)=-1.d0
      tl(2)=-0.5d0
      tl(3)=0.d0
      tl(4)=+0.5d0
      tl(5)=+1.d0
      wl(1)=1.d0/6.d0
      wl(2)=4.d0/6.d0
      wl(3)=2.d0/6.d0
      wl(4)=4.d0/6.d0
      wl(5)=1.d0/6.d0
!
      gp(1)=-0.577350269189626d0
      gp(2)=+0.577350269189626d0
!
      fint(:)=0.d0
      kdiag(:)=0.d0
!
      do ii=1,2
        do jj=1,2
          call um4w_shp(gp(ii),gp(jj),Nrs,dNr,dNs)
          do kk=1,3
            g1(kk)=0.d0
            g2(kk)=0.d0
            do i=1,4
              g1(kk)=g1(kk)+dNr(i)*X(i,kk)
              g2(kk)=g2(kk)+dNs(i)*X(i,kk)
            enddo
          enddo
          call um4_cross(g1,g2,c)
          detJ2=dsqrt(c(1)*c(1)+c(2)*c(2)+c(3)*c(3))
          do kk=1,3
            nrm(kk)=c(kk)/detJ2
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
          Tm(1,1)=ga1*ga1
          Tm(1,2)=2.d0*ga1*ga2
          Tm(1,3)=ga2*ga2
          Tm(2,1)=gb1*gb1
          Tm(2,2)=2.d0*gb1*gb2
          Tm(2,3)=gb2*gb2
          Tm(3,1)=2.d0*ga1*gb1
          Tm(3,2)=2.d0*(ga1*gb2+ga2*gb1)
          Tm(3,3)=2.d0*ga2*gb2
!
          if(mitcmem) then
            do kk=1,3
              do n=1,12
                Eab12(kk,n)=0.25d0*(ET(kk,n,1)+ET(kk,n,2)
     &               +ET(kk,n,3)+ET(kk,n,4))
     &               +0.5d0*(ET(kk,n,4)-ET(kk,n,3))*gp(ii)
     &               +0.5d0*(ET(kk,n,2)-ET(kk,n,1))*gp(jj)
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
          do i=1,4
            do kk=1,3
              EmemW(1,6*(i-1)+kk)=Eab12(1,3*(i-1)+kk)
              EmemW(2,6*(i-1)+kk)=Eab12(2,3*(i-1)+kk)
              EmemW(3,6*(i-1)+kk)=Eab12(3,3*(i-1)+kk)
            enddo
          enddo
!
          call um4w_dbend(Nrs,dNr,dNs,Vn,g1,g2,h,Eb1,Eb2)
          call um4w_shear(X,Vn,h,gp(ii),gp(jj),Bsw)
!
          do it=1,5
            tk=tl(it)
            wk=wl(it)*0.5d0*h*detJ2
            do kk=1,3
              q1=0.d0
              q2=0.d0
              q3=0.d0
              do n=1,24
                q1=q1+(EmemW(1,n)+tk*Eb1(1,n)+tk*tk*Eb2(1,n))
     &               *ueg(n)
                q2=q2+(EmemW(2,n)+tk*Eb1(2,n)+tk*tk*Eb2(2,n))
     &               *ueg(n)
                q3=q3+(EmemW(3,n)+tk*Eb1(3,n)+tk*tk*Eb2(3,n))
     &               *ueg(n)
              enddo
              cov(1)=q1
              cov(2)=q2
              cov(3)=q3
              epsl(kk)=Tm(kk,1)*cov(1)+Tm(kk,2)*cov(2)
     &             +Tm(kk,3)*cov(3)
              do n=1,24
                q1=EmemW(1,n)+tk*Eb1(1,n)+tk*tk*Eb2(1,n)
                q2=EmemW(2,n)+tk*Eb1(2,n)+tk*tk*Eb2(2,n)
                q3=EmemW(3,n)+tk*Eb1(3,n)+tk*tk*Eb2(3,n)
                Bt(kk,n)=Tm(kk,1)*q1+Tm(kk,2)*q2+Tm(kk,3)*q3
              enddo
            enddo
            call um4pl_eps(epsl,E,un,plicon,nplicon,npmat_,ntmat_,
     &           imat,sig,Qm)
            do n=1,24
              dd=0.d0
              do kk=1,3
                dd=dd+Bt(kk,n)*sig(kk)
              enddo
              fint(n)=fint(n)+wk*dd
              dd=0.d0
              do kk=1,3
                dd=dd+Bt(kk,n)*(Qm(kk,1)*Bt(1,n)+Qm(kk,2)
     &               *Bt(2,n)+Qm(kk,3)*Bt(3,n))
              enddo
              kdiag(n)=kdiag(n)+wk*dd
            enddo
          enddo
!
!         elastic transverse shear
          dshear(1)=0.d0
          dshear(2)=0.d0
          do kk=1,2
            dd=0.d0
            do n=1,24
              dd=dd+Bsw(kk,n)*ueg(n)
            enddo
            dshear(kk)=dd
          enddo
          do kk=1,2
            q1=Qs(kk,1)*dshear(1)+Qs(kk,2)*dshear(2)
            do n=1,24
              fint(n)=fint(n)+q1*Bsw(kk,n)*h*detJ2
              kdiag(n)=kdiag(n)+Bsw(kk,n)*(Qs(kk,1)*Bsw(1,n)
     &             +Qs(kk,2)*Bsw(2,n))*h*detJ2
            enddo
          enddo
        enddo
      enddo
!
!     drilling penalty force along the nodal directors
      kdmax=0.d0
      do n=1,24
        if(kdmax.lt.dabs(kdiag(n))) kdmax=dabs(kdiag(n))
      enddo
      do i=1,4
        dd=0.d0
        do l=1,3
          dd=dd+Vn(i,l)*ueg(6*(i-1)+3+l)
        enddo
        do l=1,3
          fint(6*(i-1)+3+l)=fint(6*(i-1)+3+l)+kdmax*1.d-2*dd*Vn(i,l)
        enddo
      enddo
      return
      end
