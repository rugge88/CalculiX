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
!     flow-theory layered warped (covariant) stiffness: as um4pl_Kw
!     with the incremental constitutive update; used by UM5.
!     State tuple order: kk = (gp-1)*5 + layer,
!     gp = ii + 2*(jj-1) over the 2x2 gauss loop, layer = 1..5.
!
      subroutine um4plflow_Kw(X,Vn,h,ueg,E,un,Qs,mitcmem,plicon,nplicon,
     &     npmat_,ntmat_,imat,stini,K)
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
      real*8 stini(4,20),stn(4),stnew(4)
      integer kgp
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
      kgp=0
!
      do ii=1,2
        do jj=1,2
          kgp=kgp+1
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
            kk=kgp*5+it-5
            do n=1,4
              stn(n)=stini(n,kk)
            enddo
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
            call um4pl_flow_eps(epsl,stn,E,un,plicon,nplicon,
     &           npmat_,ntmat_,imat,sig,Qm,stnew)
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
!     NLGEOM variant of um4pl_fintg_flat: the membrane strain gets
!     the Green-Lagrange quadratic correction 1/2 q (translation
!     gradients of ushell, same formulas as cora_fgeoN), and the
!     membrane stress resultants per unit reference area at the 4
!     Gauss points are returned in fngp(3,4) (kp order: (-,-),(+,-),
!     (+,+),(-,+)) for the corotational geometric term cora_fgeoN
      subroutine um4pl_fintgN_flat(x,ET,h,ushell,E,un,plicon,nplicon,
     &     npmat_,ntmat_,imat,fint,fngp)
      implicit none
      integer npmat_,ntmat_,imat
      integer nplicon(0:ntmat_,*)
      real*8 x(4,3),ET(3,12,4),h,ushell(24),E,un
      real*8 plicon(0:2*npmat_,ntmat_,*)
      real*8 fint(24),fngp(3,4)
      real*8 Nrs(4),dNr(4),dNs(4),Jm(2,2),invJm(2,2)
      real*8 detJm,detinvJm,dNx(4),dNy(4)
      real*8 bm(3,24),bb(3,24),Bl(3,24),Qm(3,3)
      real*8 epsl(3),sig(3),g_p(4,2),dd,wk
      real*8 tl(5),wl(5),g(6),q(3)
      integer i,n,kp,l,kk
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
      fngp(:,:)=0.d0
!
      do kp=1,4
        call us4_Ni(g_p(kp,1),g_p(kp,2),x,Nrs,dNr,dNs,Jm,
     &       invJm,detJm,detinvJm,dNx,dNy)
        call um4_Bm(x,ET,g_p(kp,1),g_p(kp,2),bm)
        call us4_Bbi(dNx,dNy,bb)
!
!     translation gradients and Green-Lagrange quadratic term
!
        do i=1,6
          g(i)=0.d0
        enddo
        do n=1,4
          g(1)=g(1)+dNx(n)*ushell(6*(n-1)+1)
          g(2)=g(2)+dNy(n)*ushell(6*(n-1)+1)
          g(3)=g(3)+dNx(n)*ushell(6*(n-1)+2)
          g(4)=g(4)+dNy(n)*ushell(6*(n-1)+2)
          g(5)=g(5)+dNx(n)*ushell(6*(n-1)+3)
          g(6)=g(6)+dNy(n)*ushell(6*(n-1)+3)
        enddo
        q(1)=g(1)*g(1)+g(3)*g(3)+g(5)*g(5)
        q(2)=g(2)*g(2)+g(4)*g(4)+g(6)*g(6)
        q(3)=g(1)*g(2)+g(3)*g(4)+g(5)*g(6)
!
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
          epsl(1)=epsl(1)+0.5d0*q(1)
          epsl(2)=epsl(2)+0.5d0*q(2)
          epsl(3)=epsl(3)+0.5d0*q(3)
          call um4pl_eps(epsl,E,un,plicon,nplicon,npmat_,ntmat_,
     &         imat,sig,Qm)
          do i=1,3
            fngp(i,kp)=fngp(i,kp)+wk*sig(i)
          enddo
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
!
!     flow-theory layered warped internal force: as
!     um4pl_fintg_warped with the incremental constitutive update;
!     also returns the updated state (same tuple order as
!     um4plflow_Kw)
!
      subroutine um4plflow_fintg_warped(X,Vn,h,ueg,E,un,Qs,mitcmem,
     &     plicon,nplicon,npmat_,ntmat_,imat,stini,fint,stnew)
      implicit none
      integer npmat_,ntmat_,imat
      real*8 X(4,3),Vn(4,3),h,ueg(24),E,un,Qs(2,2)
      real*8 plicon(0:2*npmat_,ntmat_,*)
      integer nplicon(0:ntmat_,*)
      real*8 fint(24),stini(4,20),stnew(4,20),stn(4)
      logical mitcmem
      integer kgp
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
      kgp=0
!
      do ii=1,2
        do jj=1,2
          kgp=kgp+1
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
            l=kgp*5+it-5
            do n=1,4
              stn(n)=stini(n,l)
            enddo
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
            call um4pl_flow_eps(epsl,stn,E,un,plicon,nplicon,npmat_,
     &           ntmat_,imat,sig,Qm,stnew(1,l))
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
!
!     incremental (flow-theory) J2 plane-stress update from the
!     start-of-increment state, used by the UM5 element type (same
!     shell as UM4 with incremental instead of total-strain
!     plasticity). State per (gp,layer): (epl1,epl2,gam12pl,epleff)
!     in the reduced Voigt convention (comp 3 = engineering shear).
!     Exact radial return with piecewise-linear isotropic hardening
!     (bisection on the exact yield function along Ce*m) and the
!     consistent (algorithmic) tangent. With m = grad q (unit), the
!     multiplier equals the equivalent plastic strain increment.
!
      subroutine um4pl_flow_eps(eps,stn,E,un,plicon,nplicon,npmat_,
     &     ntmat_,imat,sig,Ct,stnew)
      implicit none
      integer npmat_,ntmat_,imat
      integer nplicon(0:ntmat_,*)
      real*8 eps(3),stn(4),stnew(4),E,un
      real*8 plicon(0:2*npmat_,ntmat_,*)
      real*8 sig(3),Ct(3,3)
      real*8 Ce(3,3),sigtr(3),sigs(3),q,sy,slope,epleff
      real*8 m1,m2,m3,b1,b2,b3,ndd,dd,gh,cl,ch,cc,qq
      real*8 kap,ltot,lam,lamc,lprev,syk,slk,g0,qq2
      real*8 sigtr0(3),rr(4),dsol(4),JJ(4,4),dm(3,3)
      real*8 rmax,rn,rn2,step,lnew
      real*8 Ceinv(3,3),MM(3,3),Rm3(3,3),Rm(3),mRm,det
      integer l
      integer i,j,k,iter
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
      Ceinv(1,1)=1.d0/E
      Ceinv(1,2)=-un/E
      Ceinv(2,1)=-un/E
      Ceinv(2,2)=1.d0/E
      Ceinv(3,3)=2.d0*(1.d0+un)/E
      Ceinv(1,3)=0.d0
      Ceinv(3,1)=0.d0
      Ceinv(2,3)=0.d0
      Ceinv(3,2)=0.d0
!
      epleff=stn(4)
!
!     trial stress from the stored plastic strain
!
      do i=1,3
        sigtr(i)=0.d0
        do j=1,3
          sigtr(i)=sigtr(i)+Ce(i,j)*(eps(j)-stn(j))
        enddo
      enddo
      q=dsqrt(sigtr(1)*sigtr(1)+sigtr(2)*sigtr(2)-sigtr(1)*sigtr(2)
     &     +3.d0*sigtr(3)*sigtr(3))
      call um4pl_yval(plicon,nplicon,npmat_,ntmat_,imat,epleff,
     &     sy,slope)
!
      if(q.le.sy.or.q.le.0.d0) then
c       elastic: state unchanged
        do i=1,3
          sig(i)=sigtr(i)
        enddo
        do i=1,3
          do j=1,3
            Ct(i,j)=Ce(i,j)
          enddo
        enddo
        do i=1,4
          stnew(i)=stn(i)
        enddo
        return
      endif
!
!     closest-point projection: iterate on the return direction m
!     (unit grad q at the current stress). For a fixed m the
!     residual g(lam) = q(sig - lam*Ce*m) - sy(kap + lam) is
!     convex in lam and g(0) > 0, so the first root is bracketed
!     by a geometric scan; a linearized estimate alone can
!     overshoot both roots for hoop-like trial states.
!
      do i=1,3
        sigtr0(i)=sigtr(i)
      enddo
c     backward-Euler (closest point) return solved by Newton
c     on the 4 unknowns (sig(1:3), lam):
c       R(1:3) = sig - sigtr + lam*Ce*m(sig)   (flow rule)
c       R(4)   = q(sig) - sy(epleff + lam)      (yield surface)
c     with m = grad q and the analytic Hessian of q; a line
c     search with lam >= 0 makes it robust for hoop-like
c     trial states, where a fixed return direction has no
c     root at all. The consistent tangent is the standard
c     Ce - (Ce m)(m Ce)/(m Ce m + H') at the converged point.
      ltot=0.d0
      do i=1,3
        sigtr0(i)=sigtr(i)
      enddo
      rmax=dsqrt(sigtr(1)*sigtr(1)+sigtr(2)*sigtr(2)
     &     +sigtr(3)*sigtr(3))+1.d0
      do iter=1,60
        qq=dsqrt(sigtr(1)*sigtr(1)+sigtr(2)*sigtr(2)
     &       -sigtr(1)*sigtr(2)+3.d0*sigtr(3)*sigtr(3))
        if(qq.le.1.d-14*rmax) exit
        m1=(2.d0*sigtr(1)-sigtr(2))/(2.d0*qq)
        m2=(2.d0*sigtr(2)-sigtr(1))/(2.d0*qq)
        m3=3.d0*sigtr(3)/qq
        b1=Ce(1,1)*m1+Ce(1,2)*m2+Ce(1,3)*m3
        b2=Ce(2,1)*m1+Ce(2,2)*m2+Ce(2,3)*m3
        b3=Ce(3,1)*m1+Ce(3,2)*m2+Ce(3,3)*m3
        call um4pl_yval(plicon,nplicon,npmat_,ntmat_,imat,
     &       epleff+ltot,sy,slope)
        rn=dabs(qq-sy)
        do i=1,3
          if(i.eq.1) dd=b1
          if(i.eq.2) dd=b2
          if(i.eq.3) dd=b3
          rr(i)=sigtr(i)-sigtr0(i)+ltot*dd
          rn=rn+dabs(rr(i))
        enddo
        rr(4)=qq-sy
        if(rn.le.1.d-11*rmax) exit
c       Hessian of q: dm/ds = A''/(2q) - m m^T/q
        dm(1,1)=2.d0/(2.d0*qq)-m1*m1/qq
        dm(1,2)=-1.d0/(2.d0*qq)-m1*m2/qq
        dm(1,3)=-m1*m3/qq
        dm(2,1)=dm(1,2)
        dm(2,2)=2.d0/(2.d0*qq)-m2*m2/qq
        dm(2,3)=-m2*m3/qq
        dm(3,1)=dm(1,3)
        dm(3,2)=dm(2,3)
        dm(3,3)=6.d0/(2.d0*qq)-m3*m3/qq
        do i=1,3
          do j=1,3
            JJ(i,j)=0.d0
            do k=1,3
              JJ(i,j)=JJ(i,j)+Ce(i,k)*dm(k,j)
            enddo
            JJ(i,j)=ltot*JJ(i,j)
          enddo
          JJ(i,i)=JJ(i,i)+1.d0
        enddo
        JJ(1,4)=b1
        JJ(2,4)=b2
        JJ(3,4)=b3
        JJ(4,1)=m1
        JJ(4,2)=m2
        JJ(4,3)=m3
        JJ(4,4)=-slope
        do i=1,4
          rr(i)=-rr(i)
        enddo
        call um4pl_linsolve4(JJ,rr,dsol)
        if(dsol(4).lt.-ltot) dsol(4)=-ltot
c       line search on the residual norm
        step=1.d0
        do k=1,25
          do i=1,3
            sigs(i)=sigtr(i)+step*dsol(i)
          enddo
          lnew=ltot+step*dsol(4)
          qq2=dsqrt(sigs(1)*sigs(1)+sigs(2)*sigs(2)
     &         -sigs(1)*sigs(2)+3.d0*sigs(3)*sigs(3))
          call um4pl_yval(plicon,nplicon,npmat_,ntmat_,imat,
     &         epleff+lnew,syk,slk)
          rn2=dabs(qq2-syk)
          do i=1,3
            if(i.eq.1) dd=b1
            if(i.eq.2) dd=b2
            if(i.eq.3) dd=b3
            rn2=rn2+dabs(sigs(i)-sigtr0(i)+lnew*dd)
          enddo
          if(rn2.lt.rn.or.step.le.1.d-6) exit
          step=0.5d0*step
        enddo
        do i=1,3
          sigtr(i)=sigtr(i)+step*dsol(i)
        enddo
        ltot=ltot+step*dsol(4)
      enddo
!
      do i=1,3
        sig(i)=sigtr(i)
      enddo
!
!     final flow direction and the exact consistent (algorithmic)
!     tangent of the backward-Euler map:
!       R = (Ce^{-1} + lam*dm/dsig)^{-1}
!       Ct = R - (R m)(m R)/(m R m + H')
!     (reduces to the standard Ce - (Ce m)(m Ce)/(m Ce m + H')
!     as lam -> 0)
!
      do i=1,3
        sig(i)=sigtr(i)
      enddo
      qq=dsqrt(sig(1)*sig(1)+sig(2)*sig(2)-sig(1)*sig(2)
     &     +3.d0*sig(3)*sig(3))
      if(qq.gt.0.d0) then
        m1=(2.d0*sig(1)-sig(2))/(2.d0*qq)
        m2=(2.d0*sig(2)-sig(1))/(2.d0*qq)
        m3=3.d0*sig(3)/qq
      endif
      stnew(1)=stn(1)+ltot*m1
      stnew(2)=stn(2)+ltot*m2
      stnew(3)=stn(3)+ltot*m3
      stnew(4)=epleff+ltot
!
      call um4pl_yval(plicon,nplicon,npmat_,ntmat_,imat,
     &     stnew(4),sy,slope)
      if(ltot.le.0.d0) then
c       degenerate: elastic tangent
        do i=1,3
          do j=1,3
            Ct(i,j)=Ce(i,j)
          enddo
        enddo
      else
        dm(1,1)=2.d0/(2.d0*qq)-m1*m1/qq
        dm(1,2)=-1.d0/(2.d0*qq)-m1*m2/qq
        dm(1,3)=-m1*m3/qq
        dm(2,1)=dm(1,2)
        dm(2,2)=2.d0/(2.d0*qq)-m2*m2/qq
        dm(2,3)=-m2*m3/qq
        dm(3,1)=dm(1,3)
        dm(3,2)=dm(2,3)
        dm(3,3)=6.d0/(2.d0*qq)-m3*m3/qq
        do i=1,3
          do j=1,3
            MM(i,j)=Ceinv(i,j)+ltot*dm(i,j)
          enddo
        enddo
        call um4_inv3(MM,Rm3,det)
        do i=1,3
          Rm(i)=Rm3(i,1)*m1+Rm3(i,2)*m2+Rm3(i,3)*m3
        enddo
        mRm=m1*Rm(1)+m2*Rm(2)+m3*Rm(3)
        if(mRm+slope.le.0.d0) then
          do i=1,3
            do j=1,3
              Ct(i,j)=Rm3(i,j)
            enddo
          enddo
        else
          do i=1,3
            do j=1,3
              Ct(i,j)=Rm3(i,j)-Rm(i)*Rm(j)/(mRm+slope)
            enddo
          enddo
        endif
      endif
      return
      end
!     dense 4x4 Gaussian elimination with partial pivoting:
!     solves JJ * x = rhs (JJ overwritten)
      subroutine um4pl_linsolve4(A,rhs,x)
      implicit none
      real*8 A(4,4),rhs(4),x(4),fac,smx,tmp
      integer i,j,k,p
      do k=1,3
        p=k
        smx=dabs(A(k,k))
        do i=k+1,4
          if(dabs(A(i,k)).gt.smx) then
            smx=dabs(A(i,k))
            p=i
          endif
        enddo
        if(smx.le.0.d0) then
          x=0.d0
          return
        endif
        if(p.ne.k) then
          do j=k,4
            tmp=A(k,j)
            A(k,j)=A(p,j)
            A(p,j)=tmp
          enddo
          tmp=rhs(k)
          rhs(k)=rhs(p)
          rhs(p)=tmp
        endif
        do i=k+1,4
          fac=A(i,k)/A(k,k)
          do j=k,4
            A(i,j)=A(i,j)-fac*A(k,j)
          enddo
          rhs(i)=rhs(i)-fac*rhs(k)
        enddo
      enddo
      do k=4,1,-1
        smx=0.d0
        do j=k+1,4
          smx=smx+A(k,j)*x(j)
        enddo
        if(dabs(A(k,k)).le.0.d0) then
          x(k)=0.d0
        else
          x(k)=(rhs(k)-smx)/A(k,k)
        endif
      enddo
      return
      end
!
!     flow-theory layered flat stiffness: same structure as um4pl_Kf
!     with the incremental constitutive update (state from the
!     increment start); used by UM5. State tuple order:
!     kk = (kp-1)*5 + l  (kp = 2x2 gauss point, l = 1..5 simpson
!     layers t = -1,-0.5,0,+0.5,+1)
!
      subroutine um4plflow_Kf(x,ET,h,ushell,E,un,plicon,nplicon,
     &     npmat_,ntmat_,imat,stini,K)
      implicit none
      integer npmat_,ntmat_,imat
      integer nplicon(0:ntmat_,*)
      real*8 x(4,3),ET(3,12,4),h,ushell(24),E,un
      real*8 plicon(0:2*npmat_,ntmat_,*)
      real*8 stini(4,20),K(24,24)
      real*8 Nrs(4),dNr(4),dNs(4),Jm(2,2),invJm(2,2)
      real*8 detJm,detinvJm,dNx(4),dNy(4)
      real*8 bm(3,24),bb(3,24),Bl(3,24),Qm(3,3)
      real*8 epsl(3),sig(3),g_p(4,2),dd,wk,stn(4),stnew(4)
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
      kk=0
      do kp=1,4
        call us4_Ni(g_p(kp,1),g_p(kp,2),x,Nrs,dNr,dNs,Jm,
     &       invJm,detJm,detinvJm,dNx,dNy)
        call um4_Bm(x,ET,g_p(kp,1),g_p(kp,2),bm)
        call us4_Bbi(dNx,dNy,bb)
        do l=1,5
          kk=kk+1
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
          do i=1,4
            stn(i)=stini(i,kk)
          enddo
          call um4pl_flow_eps(epsl,stn,E,un,plicon,nplicon,npmat_,
     &         ntmat_,imat,sig,Qm,stnew)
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
!     flow-theory layered flat internal force; also returns the
!     updated state
!
      subroutine um4plflow_fintg_flat(x,ET,h,ushell,E,un,plicon,
     &     nplicon,npmat_,ntmat_,imat,stini,fint,stnew)
      implicit none
      integer npmat_,ntmat_,imat
      integer nplicon(0:ntmat_,*)
      real*8 x(4,3),ET(3,12,4),h,ushell(24),E,un
      real*8 plicon(0:2*npmat_,ntmat_,*)
      real*8 stini(4,20),stnew(4,20),fint(24)
      real*8 Nrs(4),dNr(4),dNs(4),Jm(2,2),invJm(2,2)
      real*8 detJm,detinvJm,dNx(4),dNy(4)
      real*8 bm(3,24),bb(3,24),Bl(3,24),Qm(3,3)
      real*8 epsl(3),sig(3),g_p(4,2),dd,wk,stn(4)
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
      kk=0
      do kp=1,4
        call us4_Ni(g_p(kp,1),g_p(kp,2),x,Nrs,dNr,dNs,Jm,
     &       invJm,detJm,detinvJm,dNx,dNy)
        call um4_Bm(x,ET,g_p(kp,1),g_p(kp,2),bm)
        call us4_Bbi(dNx,dNy,bb)
        do l=1,5
          kk=kk+1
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
          do i=1,4
            stn(i)=stini(i,kk)
          enddo
          call um4pl_flow_eps(epsl,stn,E,un,plicon,nplicon,npmat_,
     &         ntmat_,imat,sig,Qm,stnew(1,kk))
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
!     NLGEOM variant of um4plflow_fintg_flat: Green-Lagrange
!     quadratic membrane correction 1/2 q (same formulas as
!     cora_fgeoN) and membrane stress resultants fngp(3,4) per Gauss
!     point for the corotational geometric term cora_fgeoN
      subroutine um4plflow_fintgN_flat(x,ET,h,ushell,E,un,plicon,
     &     nplicon,npmat_,ntmat_,imat,stini,fint,fngp,stnew)
      implicit none
      integer npmat_,ntmat_,imat
      integer nplicon(0:ntmat_,*)
      real*8 x(4,3),ET(3,12,4),h,ushell(24),E,un
      real*8 plicon(0:2*npmat_,ntmat_,*)
      real*8 stini(4,20),stnew(4,20),fint(24),fngp(3,4)
      real*8 Nrs(4),dNr(4),dNs(4),Jm(2,2),invJm(2,2)
      real*8 detJm,detinvJm,dNx(4),dNy(4)
      real*8 bm(3,24),bb(3,24),Bl(3,24),Qm(3,3)
      real*8 epsl(3),sig(3),g_p(4,2),dd,wk,stn(4)
      real*8 tl(5),wl(5),g(6),q(3)
      integer i,n,kp,l,kk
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
      fngp(:,:)=0.d0
      kk=0
      do kp=1,4
        call us4_Ni(g_p(kp,1),g_p(kp,2),x,Nrs,dNr,dNs,Jm,
     &       invJm,detJm,detinvJm,dNx,dNy)
        call um4_Bm(x,ET,g_p(kp,1),g_p(kp,2),bm)
        call us4_Bbi(dNx,dNy,bb)
!
!     translation gradients and Green-Lagrange quadratic term
!
        do i=1,6
          g(i)=0.d0
        enddo
        do n=1,4
          g(1)=g(1)+dNx(n)*ushell(6*(n-1)+1)
          g(2)=g(2)+dNy(n)*ushell(6*(n-1)+1)
          g(3)=g(3)+dNx(n)*ushell(6*(n-1)+2)
          g(4)=g(4)+dNy(n)*ushell(6*(n-1)+2)
          g(5)=g(5)+dNx(n)*ushell(6*(n-1)+3)
          g(6)=g(6)+dNy(n)*ushell(6*(n-1)+3)
        enddo
        q(1)=g(1)*g(1)+g(3)*g(3)+g(5)*g(5)
        q(2)=g(2)*g(2)+g(4)*g(4)+g(6)*g(6)
        q(3)=g(1)*g(2)+g(3)*g(4)+g(5)*g(6)
!
        do l=1,5
          kk=kk+1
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
          epsl(1)=epsl(1)+0.5d0*q(1)
          epsl(2)=epsl(2)+0.5d0*q(2)
          epsl(3)=epsl(3)+0.5d0*q(3)
          do i=1,4
            stn(i)=stini(i,kk)
          enddo
          call um4pl_flow_eps(epsl,stn,E,un,plicon,nplicon,npmat_,
     &         ntmat_,imat,sig,Qm,stnew(1,kk))
          do i=1,3
            fngp(i,kp)=fngp(i,kp)+wk*sig(i)
          enddo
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
!     NLGEOM flat plastic fint for the corotational UM4, packaged as
!     a pure function of the GLOBAL element state (xgd,xg0,vl6,r0):
!     local layered plastic fint with Green-Lagrange membrane
!     strain + elastic shear + drilling penalty in the corotational
!     local frame, projected with P plus the geometric term built
!     from the membrane resultants. Used by resultsmech_um4 for the
!     residual and by e_c3d_um4 (by finite differences) for the
!     consistent tangent. x/ET/Ds are the corotational local
!     reference geometry, its strain-displacement data and the
!     elastic shear stiffness; kdmax is the drilling scale.
      subroutine um4pl_fintg_cora(xgd,xg0,vl6,r0,nope,x,ET,h,Ds,
     &     kdmax,E,un,plicon,nplicon,npmat_,ntmat_,imat,fint)
      implicit none
      integer npmat_,ntmat_,imat,nope
      integer nplicon(0:ntmat_,*)
      real*8 xgd(4,3),xg0(4,3),vl6(6,4),r0(3,3,4)
      real*8 x(4,3),ET(3,12,4),h,Ds(2,2),kdmax,E,un
      real*8 plicon(0:2*npmat_,ntmat_,*)
      real*8 fint(24)
      real*8 xl(4,3),uloc(24),tm(3,3),tmg(24,24),yloc(4,3)
      real*8 floc(24),fngp(3,4),Ks(24,24)
      integer i,j
!
      do i=1,nope
        do j=1,3
          xl(i,j)=x(i,j)
        enddo
      enddo
      call cora_setup(xgd,xg0,vl6,nope,r0,0,tm,tmg,xl,uloc,yloc)
      call um4pl_fintgN_flat(xl,ET,h,uloc,E,un,plicon,nplicon,
     &     npmat_,ntmat_,imat,floc,fngp)
      call um4_Ks(xl,Ds,Ks)
      floc=floc+matmul(Ks,uloc)
      floc(6)=floc(6)+kdmax/10000.d0*uloc(6)
      floc(12)=floc(12)+kdmax/10000.d0*uloc(12)
      floc(18)=floc(18)+kdmax/10000.d0*uloc(18)
      floc(24)=floc(24)+kdmax/10000.d0*uloc(24)
      call cora_fintp(xgd,xg0,vl6,nope,r0,0,floc,fngp,fint)
      return
      end
!
!     same for UM5 (flow theory): the start-of-increment state stini
!     is an input (kept fixed under the finite-difference tangent),
!     the updated state stnew is returned
      subroutine um4plflow_fintg_cora(xgd,xg0,vl6,r0,nope,x,ET,h,Ds,
     &     kdmax,E,un,plicon,nplicon,npmat_,ntmat_,imat,stini,fint,
     &     stnew)
      implicit none
      integer npmat_,ntmat_,imat,nope
      integer nplicon(0:ntmat_,*)
      real*8 xgd(4,3),xg0(4,3),vl6(6,4),r0(3,3,4)
      real*8 x(4,3),ET(3,12,4),h,Ds(2,2),kdmax,E,un
      real*8 plicon(0:2*npmat_,ntmat_,*)
      real*8 stini(4,20),stnew(4,20),fint(24)
      real*8 xl(4,3),uloc(24),tm(3,3),tmg(24,24),yloc(4,3)
      real*8 floc(24),fngp(3,4),Ks(24,24)
      integer i,j
!
      do i=1,nope
        do j=1,3
          xl(i,j)=x(i,j)
        enddo
      enddo
      call cora_setup(xgd,xg0,vl6,nope,r0,0,tm,tmg,xl,uloc,yloc)
      call um4plflow_fintgN_flat(xl,ET,h,uloc,E,un,plicon,nplicon,
     &     npmat_,ntmat_,imat,stini,floc,fngp,stnew)
      call um4_Ks(xl,Ds,Ks)
      floc=floc+matmul(Ks,uloc)
      floc(6)=floc(6)+kdmax/10000.d0*uloc(6)
      floc(12)=floc(12)+kdmax/10000.d0*uloc(12)
      floc(18)=floc(18)+kdmax/10000.d0*uloc(18)
      floc(24)=floc(24)+kdmax/10000.d0*uloc(24)
      call cora_fintp(xgd,xg0,vl6,nope,r0,0,floc,fngp,fint)
      return
      end
      subroutine um4pl_fintgN_warped(X,Vn,h,ueg,E,un,Qs,mitcmem,plicon,
     &     nplicon,npmat_,ntmat_,imat,fint,fngp)
      implicit none
      integer npmat_,ntmat_,imat
      real*8 X(4,3),Vn(4,3),h,ueg(24),E,un,Qs(2,2)
      real*8 plicon(0:2*npmat_,ntmat_,*)
      integer nplicon(0:ntmat_,*)
      real*8 fint(24),fngp(3,4)
      logical mitcmem
      real*8 Nrs(4),dNr(4),dNs(4),g1(3),g2(3),c(3),nrm(3)
      real*8 e1l(3),e2l(3),e3l(3),Aq(3,3),Bq(3,3),Ainv(3,3),det
      real*8 gam(4),ET(3,12,4),Eab12(3,12),EmemW(3,24)
      real*8 Eb1(3,24),Eb2(3,24),Bsw(2,24),Bt(3,24),Qm(3,3)
      real*8 Tm(3,3),epsl(3),sig(3),cov(3),gp(2),dd,detJ2,kdmax
      real*8 ga1,ga2,gb1,gb2,q1,q2,q3,tk,wk,dshear(2),kdiag(24)
     &     ,Tmc(3,3),TmcI(3,3),TmI(3,3),covadd(3),sigc(3)
     &     ,g6(6),qc(3),N2(4),dN2r(4),dN2s(4),Jm2(2,2),invJm2(2,2)
     &     ,detJm2,detinvJm2,dNx2(4),dNy2(4),dtt
      integer kp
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
      fngp(:,:)=0.d0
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
!     NLGEOM: Green-Lagrange quadratic membrane correction 1/2 q in the
!     cora Cartesian frame (X is the corotational local reference
!     geometry, ueg the local displacements), rotated into the local
!     (e1l,e2l) frame through Tmc; fngp accumulates the membrane
!     stress resultants in the cora frame for cora_fgeoN
!
          call um4_inv3(Tm,TmI,dtt)
          call us4_Ni(gp(ii),gp(jj),X,N2,dN2r,dN2s,Jm2,invJm2,detJm2,
     &         detinvJm2,dNx2,dNy2)
          do kk=1,6
            g6(kk)=0.d0
          enddo
          do n=1,4
            g6(1)=g6(1)+dNx2(n)*ueg(6*(n-1)+1)
            g6(2)=g6(2)+dNy2(n)*ueg(6*(n-1)+1)
            g6(3)=g6(3)+dNx2(n)*ueg(6*(n-1)+2)
            g6(4)=g6(4)+dNy2(n)*ueg(6*(n-1)+2)
            g6(5)=g6(5)+dNx2(n)*ueg(6*(n-1)+3)
            g6(6)=g6(6)+dNy2(n)*ueg(6*(n-1)+3)
          enddo
          qc(1)=g6(1)*g6(1)+g6(3)*g6(3)+g6(5)*g6(5)
          qc(2)=g6(2)*g6(2)+g6(4)*g6(4)+g6(6)*g6(6)
          qc(3)=g6(1)*g6(2)+g6(3)*g6(4)+g6(5)*g6(6)
          Tmc(1,1)=Ainv(1,1)*Ainv(1,1)
          Tmc(1,2)=2.d0*Ainv(1,1)*Ainv(1,2)
          Tmc(1,3)=Ainv(1,2)*Ainv(1,2)
          Tmc(2,1)=Ainv(2,1)*Ainv(2,1)
          Tmc(2,2)=2.d0*Ainv(2,1)*Ainv(2,2)
          Tmc(2,3)=Ainv(2,2)*Ainv(2,2)
          Tmc(3,1)=2.d0*Ainv(1,1)*Ainv(2,1)
          Tmc(3,2)=2.d0*(Ainv(1,1)*Ainv(2,2)+Ainv(1,2)*Ainv(2,1))
          Tmc(3,3)=2.d0*Ainv(1,2)*Ainv(2,2)
          call um4_inv3(Tmc,TmcI,dtt)
          do kk=1,3
            covadd(kk)=0.d0
            do l=1,3
              covadd(kk)=covadd(kk)+TmcI(kk,l)*0.5d0*qc(l)
            enddo
          enddo
          if(ii.eq.1.and.jj.eq.1) then
            kp=1
          elseif(ii.eq.2.and.jj.eq.1) then
            kp=2
          elseif(ii.eq.2.and.jj.eq.2) then
            kp=3
          else
            kp=4
          endif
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
              cov(1)=q1+covadd(1)
              cov(2)=q2+covadd(2)
              cov(3)=q3+covadd(3)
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
            do kk=1,3
              sigc(kk)=0.d0
              do l=1,3
                do m=1,3
                  sigc(kk)=sigc(kk)+Tmc(kk,l)*TmI(l,m)*sig(m)
                enddo
              enddo
              fngp(kk,kp)=fngp(kk,kp)+wk*sigc(kk)
            enddo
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
      subroutine um4plflow_fintgN_warped(X,Vn,h,ueg,E,un,Qs,mitcmem,
     &     plicon,nplicon,npmat_,ntmat_,imat,stini,fint,fngp,stnew)
      implicit none
      integer npmat_,ntmat_,imat
      real*8 X(4,3),Vn(4,3),h,ueg(24),E,un,Qs(2,2)
      real*8 plicon(0:2*npmat_,ntmat_,*)
      integer nplicon(0:ntmat_,*)
      real*8 fint(24),stini(4,20),stnew(4,20),stn(4),fngp(3,4)
      logical mitcmem
      integer kgp
      real*8 Nrs(4),dNr(4),dNs(4),g1(3),g2(3),c(3),nrm(3)
      real*8 e1l(3),e2l(3),e3l(3),Aq(3,3),Bq(3,3),Ainv(3,3),det
      real*8 gam(4),ET(3,12,4),Eab12(3,12),EmemW(3,24)
      real*8 Eb1(3,24),Eb2(3,24),Bsw(2,24),Bt(3,24),Qm(3,3)
      real*8 Tm(3,3),epsl(3),sig(3),cov(3),gp(2),dd,detJ2,kdmax
      real*8 ga1,ga2,gb1,gb2,q1,q2,q3,tk,wk,dshear(2),kdiag(24)
     &     ,Tmc(3,3),TmcI(3,3),TmI(3,3),covadd(3),sigc(3)
     &     ,g6(6),qc(3),N2(4),dN2r(4),dN2s(4),Jm2(2,2),invJm2(2,2)
     &     ,detJm2,detinvJm2,dNx2(4),dNy2(4),dtt
      integer kp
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
      fngp(:,:)=0.d0
      kdiag(:)=0.d0
      kgp=0
!
      do ii=1,2
        do jj=1,2
          kgp=kgp+1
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
!     NLGEOM: Green-Lagrange quadratic membrane correction 1/2 q in the
!     cora Cartesian frame (X is the corotational local reference
!     geometry, ueg the local displacements), rotated into the local
!     (e1l,e2l) frame through Tmc; fngp accumulates the membrane
!     stress resultants in the cora frame for cora_fgeoN
!
          call um4_inv3(Tm,TmI,dtt)
          call us4_Ni(gp(ii),gp(jj),X,N2,dN2r,dN2s,Jm2,invJm2,detJm2,
     &         detinvJm2,dNx2,dNy2)
          do kk=1,6
            g6(kk)=0.d0
          enddo
          do n=1,4
            g6(1)=g6(1)+dNx2(n)*ueg(6*(n-1)+1)
            g6(2)=g6(2)+dNy2(n)*ueg(6*(n-1)+1)
            g6(3)=g6(3)+dNx2(n)*ueg(6*(n-1)+2)
            g6(4)=g6(4)+dNy2(n)*ueg(6*(n-1)+2)
            g6(5)=g6(5)+dNx2(n)*ueg(6*(n-1)+3)
            g6(6)=g6(6)+dNy2(n)*ueg(6*(n-1)+3)
          enddo
          qc(1)=g6(1)*g6(1)+g6(3)*g6(3)+g6(5)*g6(5)
          qc(2)=g6(2)*g6(2)+g6(4)*g6(4)+g6(6)*g6(6)
          qc(3)=g6(1)*g6(2)+g6(3)*g6(4)+g6(5)*g6(6)
          Tmc(1,1)=Ainv(1,1)*Ainv(1,1)
          Tmc(1,2)=2.d0*Ainv(1,1)*Ainv(1,2)
          Tmc(1,3)=Ainv(1,2)*Ainv(1,2)
          Tmc(2,1)=Ainv(2,1)*Ainv(2,1)
          Tmc(2,2)=2.d0*Ainv(2,1)*Ainv(2,2)
          Tmc(2,3)=Ainv(2,2)*Ainv(2,2)
          Tmc(3,1)=2.d0*Ainv(1,1)*Ainv(2,1)
          Tmc(3,2)=2.d0*(Ainv(1,1)*Ainv(2,2)+Ainv(1,2)*Ainv(2,1))
          Tmc(3,3)=2.d0*Ainv(1,2)*Ainv(2,2)
          call um4_inv3(Tmc,TmcI,dtt)
          do kk=1,3
            covadd(kk)=0.d0
            do l=1,3
              covadd(kk)=covadd(kk)+TmcI(kk,l)*0.5d0*qc(l)
            enddo
          enddo
          if(ii.eq.1.and.jj.eq.1) then
            kp=1
          elseif(ii.eq.2.and.jj.eq.1) then
            kp=2
          elseif(ii.eq.2.and.jj.eq.2) then
            kp=3
          else
            kp=4
          endif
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
            l=kgp*5+it-5
            do n=1,4
              stn(n)=stini(n,l)
            enddo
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
              cov(1)=q1+covadd(1)
              cov(2)=q2+covadd(2)
              cov(3)=q3+covadd(3)
              epsl(kk)=Tm(kk,1)*cov(1)+Tm(kk,2)*cov(2)
     &             +Tm(kk,3)*cov(3)
              do n=1,24
                q1=EmemW(1,n)+tk*Eb1(1,n)+tk*tk*Eb2(1,n)
                q2=EmemW(2,n)+tk*Eb1(2,n)+tk*tk*Eb2(2,n)
                q3=EmemW(3,n)+tk*Eb1(3,n)+tk*tk*Eb2(3,n)
                Bt(kk,n)=Tm(kk,1)*q1+Tm(kk,2)*q2+Tm(kk,3)*q3
              enddo
            enddo
            call um4pl_flow_eps(epsl,stn,E,un,plicon,nplicon,npmat_,
     &           ntmat_,imat,sig,Qm,stnew(1,l))
            do kk=1,3
              sigc(kk)=0.d0
              do l=1,3
                do m=1,3
                  sigc(kk)=sigc(kk)+Tmc(kk,l)*TmI(l,m)*sig(m)
                enddo
              enddo
              fngp(kk,kp)=fngp(kk,kp)+wk*sigc(kk)
            enddo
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
!
!     NLGEOM warped plastic fint for the corotational UM4, packaged as
!     a pure function of the GLOBAL element state: warped covariant
!     layered plastic fint with Green-Lagrange membrane correction on
!     the corotational local reference geometry (directors rotated
!     into the cora frame), projected with P plus the geometric term
!     from the membrane resultants fngp. Used by resultsmech_um4 for
!     the residual and by e_c3d_um4 (by finite differences) for the
!     consistent tangent
      subroutine um4pl_fintgN_warped_cora(xgd,xg0,vl6,r0,nope,konl,x,
     &     h,Qs,mitcmem,E,un,plicon,nplicon,npmat_,ntmat_,imat,fint)
      implicit none
      integer npmat_,ntmat_,imat,nope
      integer nplicon(0:ntmat_,*),konl(4)
      real*8 xgd(4,3),xg0(4,3),vl6(6,4),r0(3,3,4)
      real*8 x(4,3),h,Qs(2,2),E,un
      real*8 plicon(0:2*npmat_,ntmat_,*)
      real*8 fint(24)
      logical mitcmem
      real*8 xl(4,3),uloc(24),tm(3,3),tmg(24,24),yloc(4,3)
      real*8 Vn(4,3),Vnc(4,3),floc(24),fngp(3,4)
      integer i,j,k
!
      do i=1,nope
        do j=1,3
          xl(i,j)=x(i,j)
        enddo
      enddo
      call cora_setup(xgd,xg0,vl6,nope,r0,0,tm,tmg,xl,uloc,yloc)
      call um4w_dirs(xg0,konl,Vn)
      do k=1,nope
        do j=1,3
          Vnc(k,j)=tm(j,1)*Vn(k,1)+tm(j,2)*Vn(k,2)+tm(j,3)*Vn(k,3)
        enddo
      enddo
      call um4pl_fintgN_warped(xl,Vnc,h,uloc,E,un,Qs,mitcmem,plicon,
     &     nplicon,npmat_,ntmat_,imat,floc,fngp)
      call cora_fintp(xgd,xg0,vl6,nope,r0,0,floc,fngp,fint)
      return
      end
!
!     same for UM5 (flow theory): stini is the start-of-increment
!     state (kept fixed under the finite-difference tangent), stnew
!     is returned
      subroutine um4plflow_fintgN_warped_cora(xgd,xg0,vl6,r0,nope,konl,
     &     x,h,Qs,mitcmem,E,un,plicon,nplicon,npmat_,ntmat_,imat,
     &     stini,fint,stnew)
      implicit none
      integer npmat_,ntmat_,imat,nope
      integer nplicon(0:ntmat_,*),konl(4)
      real*8 xgd(4,3),xg0(4,3),vl6(6,4),r0(3,3,4)
      real*8 x(4,3),h,Qs(2,2),E,un
      real*8 plicon(0:2*npmat_,ntmat_,*)
      real*8 stini(4,20),stnew(4,20),fint(24)
      logical mitcmem
      real*8 xl(4,3),uloc(24),tm(3,3),tmg(24,24),yloc(4,3)
      real*8 Vn(4,3),Vnc(4,3),floc(24),fngp(3,4)
      integer i,j,k
!
      do i=1,nope
        do j=1,3
          xl(i,j)=x(i,j)
        enddo
      enddo
      call cora_setup(xgd,xg0,vl6,nope,r0,0,tm,tmg,xl,uloc,yloc)
      call um4w_dirs(xg0,konl,Vn)
      do k=1,nope
        do j=1,3
          Vnc(k,j)=tm(j,1)*Vn(k,1)+tm(j,2)*Vn(k,2)+tm(j,3)*Vn(k,3)
        enddo
      enddo
      call um4plflow_fintgN_warped(xl,Vnc,h,uloc,E,un,Qs,mitcmem,plicon,
     &     nplicon,npmat_,ntmat_,imat,stini,floc,fngp,stnew)
      call cora_fintp(xgd,xg0,vl6,nope,r0,0,floc,fngp,fint)
      return
      end
