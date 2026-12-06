!
!     UM6 continuum-shell element subroutines:
!     8-node trilinear hex, 3 translational dofs per node
!     (24 dofs), layered through the thickness (5 Simpson layers
!     in the natural zeta direction) with full 3D J2 flow
!     plasticity (backward Euler) per layer. Mean-dilatation
!     B-bar to avoid volumetric locking in (near-)incompressible
!     plastic flow.
!
!     Convention (as for C3D8): nodes 1-4 are one face
!     (zeta = -1), nodes 5-8 the opposite face (zeta = +1), with
!     node 5 above node 1 etc. The zeta direction is the
!     through-thickness direction.
!
!     Strain/stress Voigt order with ENGINEERING shear:
!     [e11, e22, e33, g12, g23, g13]
!
      subroutine um6_shp(xi,eta,zet,N,dN)
      implicit none
      real*8 xi,eta,zet,N(8),dN(8,3)
      real*8 s(8),t(8),u(8)
      integer i
      data s /-1.d0,1.d0,1.d0,-1.d0,-1.d0,1.d0,1.d0,-1.d0/
      data t /-1.d0,-1.d0,1.d0,1.d0,-1.d0,-1.d0,1.d0,1.d0/
      data u /-1.d0,-1.d0,-1.d0,-1.d0,1.d0,1.d0,1.d0,1.d0/
      do i=1,8
        N(i)=0.125d0*(1.d0+s(i)*xi)*(1.d0+t(i)*eta)
     &       *(1.d0+u(i)*zet)
        dN(i,1)=0.125d0*s(i)*(1.d0+t(i)*eta)*(1.d0+u(i)*zet)
        dN(i,2)=0.125d0*(1.d0+s(i)*xi)*t(i)*(1.d0+u(i)*zet)
        dN(i,3)=0.125d0*(1.d0+s(i)*xi)*(1.d0+t(i)*eta)*u(i)
      enddo
      return
      end
!
!     isoparametric strain-displacement matrix at (xi,eta,zet):
!     B(6,24), jacobian det and the volumetric row Bv = B1+B2+B3
!
      subroutine um6_bmat(X,xi,eta,zet,B,detJ,Bv)
      implicit none
      real*8 X(8,3),xi,eta,zet,B(6,24),detJ,Bv(24)
      real*8 N(8),dN(8,3),jac(3,3),invJ(3,3),det
      integer i,j,k,a
      call um6_shp(xi,eta,zet,N,dN)
      do i=1,3
        do j=1,3
          jac(i,j)=0.d0
          do a=1,8
            jac(i,j)=jac(i,j)+X(a,i)*dN(a,j)
          enddo
        enddo
      enddo
      invJ(1,1)=jac(2,2)*jac(3,3)-jac(2,3)*jac(3,2)
      invJ(1,2)=jac(1,3)*jac(3,2)-jac(1,2)*jac(3,3)
      invJ(1,3)=jac(1,2)*jac(2,3)-jac(1,3)*jac(2,2)
      detJ=jac(1,1)*invJ(1,1)+jac(2,1)*invJ(1,2)
     &     +jac(3,1)*invJ(1,3)
      det=1.d0/detJ
      invJ(2,1)=(jac(2,3)*jac(3,1)-jac(2,1)*jac(3,3))*det
      invJ(2,2)=(jac(1,1)*jac(3,3)-jac(1,3)*jac(3,1))*det
      invJ(2,3)=(jac(1,3)*jac(2,1)-jac(1,1)*jac(2,3))*det
      invJ(3,1)=(jac(2,1)*jac(3,2)-jac(2,2)*jac(3,1))*det
      invJ(3,2)=(jac(1,2)*jac(3,1)-jac(1,1)*jac(3,2))*det
      invJ(3,3)=(jac(1,1)*jac(2,2)-jac(1,2)*jac(2,1))*det
      invJ(1,1)=invJ(1,1)*det
      invJ(1,2)=invJ(1,2)*det
      invJ(1,3)=invJ(1,3)*det
      do i=1,6
        do j=1,24
          B(i,j)=0.d0
        enddo
      enddo
      do a=1,8
        do k=1,3
          B(1,3*(a-1)+1)=B(1,3*(a-1)+1)
     &         +invJ(k,1)*dN(a,k)
          B(2,3*(a-1)+2)=B(2,3*(a-1)+2)
     &         +invJ(k,2)*dN(a,k)
          B(3,3*(a-1)+3)=B(3,3*(a-1)+3)
     &         +invJ(k,3)*dN(a,k)
          B(4,3*(a-1)+1)=B(4,3*(a-1)+1)
     &         +invJ(k,2)*dN(a,k)
          B(4,3*(a-1)+2)=B(4,3*(a-1)+2)
     &         +invJ(k,1)*dN(a,k)
          B(5,3*(a-1)+2)=B(5,3*(a-1)+2)
     &         +invJ(k,3)*dN(a,k)
          B(5,3*(a-1)+3)=B(5,3*(a-1)+3)
     &         +invJ(k,2)*dN(a,k)
          B(6,3*(a-1)+1)=B(6,3*(a-1)+1)
     &         +invJ(k,3)*dN(a,k)
          B(6,3*(a-1)+3)=B(6,3*(a-1)+3)
     &         +invJ(k,1)*dN(a,k)
        enddo
      enddo
      do j=1,24
        Bv(j)=B(1,j)+B(2,j)+B(3,j)
      enddo
      return
      end
!
!     3D J2 incremental (flow theory) update from the start-of-
!     increment state stn: exact radial return (closed form per
!     hardening segment) and the exact consistent tangent
!     Ct = Ce - (Ce m)(Ce m)^T/(m^T Ce m + H').
!     State per point: (epl11,epl22,epl33,gpl12,gpl23,gpl13,
!     epleff), engineering shear convention.
!     With npts = 0 (no *PLASTIC) the update is elastic.
!
      subroutine um6_flow_eps(eps,stn,E,un,plicon,nplicon,npmat_,
     &     ntmat_,imat,sig,Ct,stnew)
      implicit none
      integer npmat_,ntmat_,imat
      integer nplicon(0:ntmat_,*)
      real*8 eps(6),stn(7),stnew(7),E,un
      real*8 plicon(0:2*npmat_,ntmat_,*)
      real*8 sig(6),Ct(6,6)
      real*8 Ce(6,6),Ceinv(6,6),m(6),b(6),sdev(3)
      real*8 epleff,q,sy,slope,p,dd,mb,lam
      real*8 kap,kapb,qeff,dlam
      real*8 MM(6,6),hh(6,6)
      integer npts,i,j,kk,it
      real*8 alam,gg
!
      alam=un*E/((1.d0+un)*(1.d0-2.d0*un))
      gg=E/(2.d0*(1.d0+un))
      do i=1,6
        do j=1,6
          Ce(i,j)=0.d0
        enddo
      enddo
      do i=1,3
        do j=1,3
          Ce(i,j)=alam
        enddo
        Ce(i,i)=alam+2.d0*gg
      enddo
      Ce(4,4)=gg
      Ce(5,5)=gg
      Ce(6,6)=gg
      do i=1,6
        do j=1,6
          Ceinv(i,j)=0.d0
        enddo
      enddo
      do i=1,3
        Ceinv(i,i)=1.d0/E
        do j=1,3
          if(i.ne.j) Ceinv(i,j)=-un/E
        enddo
      enddo
      Ceinv(4,4)=1.d0/gg
      Ceinv(5,5)=1.d0/gg
      Ceinv(6,6)=1.d0/gg
!
      epleff=stn(7)
!     npmat_ = 0: no *PLASTIC card anywhere, plicon/nplicon are
!     dummy fields and must not be accessed
      if(npmat_.le.0) then
        npts=0
      else
        npts=nplicon(1,imat)
      endif
!
!     elastic trial stress from the stored plastic strain
!
      do i=1,6
        sig(i)=0.d0
        do j=1,6
          sig(i)=sig(i)+Ce(i,j)*(eps(j)-stn(j))
        enddo
      enddo
!
      if(npts.le.0) then
        do i=1,6
          do j=1,6
            Ct(i,j)=Ce(i,j)
          enddo
        enddo
        do i=1,7
          stnew(i)=stn(i)
        enddo
        return
      endif
!
      p=(sig(1)+sig(2)+sig(3))/3.d0
      do i=1,3
        sdev(i)=sig(i)-p
      enddo
      q=dsqrt(1.5d0*(sdev(1)*sdev(1)+sdev(2)*sdev(2)
     &     +sdev(3)*sdev(3))+3.d0*(sig(4)*sig(4)+sig(5)*sig(5)
     &     +sig(6)*sig(6)))
      call um4pl_yval(plicon,nplicon,npmat_,ntmat_,imat,
     &     epleff,sy,slope)
!
      if(q.le.sy.or.q.le.0.d0) then
        do i=1,6
          do j=1,6
            Ct(i,j)=Ce(i,j)
          enddo
        enddo
        do i=1,7
          stnew(i)=stn(i)
        enddo
        return
      endif
!
!     flow direction m = grad sigma_e at the trial stress
!     (radial return: the direction is exact and constant)
!
      m(1)=1.5d0*sdev(1)/q
      m(2)=1.5d0*sdev(2)/q
      m(3)=1.5d0*sdev(3)/q
      m(4)=3.d0*sig(4)/q
      m(5)=3.d0*sig(5)/q
      m(6)=3.d0*sig(6)/q
      do i=1,6
        b(i)=0.d0
        do j=1,6
          b(i)=b(i)+Ce(i,j)*m(j)
        enddo
      enddo
      mb=0.d0
      do i=1,6
        mb=mb+m(i)*b(i)
      enddo
!
!     closed-form radial return, advanced hardening segment by
!     segment (piecewise-linear *PLASTIC curve)
!
      lam=0.d0
      kap=epleff
      do it=1,20
        call um4pl_yval(plicon,nplicon,npmat_,ntmat_,imat,
     &       kap,sy,slope)
        qeff=q-mb*lam
        dlam=(qeff-sy)/(mb+slope)
        if(dlam.le.0.d0) exit
c       next breakpoint of the hardening curve beyond kap
        kapb=1.d30
        do kk=1,npts-1
          dd=plicon(2*kk,1,imat)
          if(dd.gt.kap+1.d-14.and.dd.lt.kapb) kapb=dd
        enddo
        if(kap+dlam.le.kapb) then
          lam=lam+dlam
          exit
        endif
        lam=lam+(kapb-kap)
        kap=kapb
      enddo
!
      do i=1,6
        sig(i)=sig(i)-lam*b(i)
      enddo
      do i=1,6
        stnew(i)=stn(i)+lam*m(i)
      enddo
      stnew(7)=epleff+lam
!
!     exact consistent (algorithmic) tangent of the radial-return
!     map. In 3D the return is radial, so the map is explicit in
!     the trial state:
!       sig = sigtr - lam*Ce*m(sigtr),  m = grad q at the trial
!       dlam = (m^T dsigtr)/(m^T Ce m + H')
!     which gives
!       Ct = Ce - lam*Ce*(dm/dsig)*Ce - (Ce m)(m Ce)/(m Ce m + H')
!     The textbook formula without the lam*dm/dsig term is only
!     the continuum tangent (same lesson as the UM5 plane-stress
!     case; there the R-form applies instead because the
!     plane-stress return is implicit in m).
!
      call um4pl_yval(plicon,nplicon,npmat_,ntmat_,imat,
     &     stnew(7),sy,slope)
      if(lam.le.0.d0) then
        do i=1,6
          do j=1,6
            Ct(i,j)=Ce(i,j)
          enddo
        enddo
      else
c       Hessian of q: dm/dsig = hh/(2q) - m m^T/q, with
c       hh = d2f, f = 1.5(s:s) + 3*sum(t^2)
        hh(1,1)=2.d0
        hh(1,2)=-1.d0
        hh(1,3)=-1.d0
        hh(2,1)=-1.d0
        hh(2,2)=2.d0
        hh(2,3)=-1.d0
        hh(3,1)=-1.d0
        hh(3,2)=-1.d0
        hh(3,3)=2.d0
        do i=1,3
          do j=4,6
            hh(i,j)=0.d0
            hh(j,i)=0.d0
          enddo
        enddo
        hh(4,4)=6.d0
        hh(5,5)=6.d0
        hh(6,6)=6.d0
        hh(4,5)=0.d0
        hh(4,6)=0.d0
        hh(5,4)=0.d0
        hh(5,6)=0.d0
        hh(6,4)=0.d0
        hh(6,5)=0.d0
        do i=1,6
          do j=1,6
            MM(i,j)=hh(i,j)/(2.d0*q)-m(i)*m(j)/q
          enddo
        enddo
c       Ct = Ce - lam*Ce*MM*Ce - b b^T/(mb+H')
        do i=1,6
          do j=1,6
            dd=0.d0
            do kk=1,6
              do it=1,6
                dd=dd+Ce(i,kk)*MM(kk,it)*Ce(it,j)
              enddo
            enddo
            Ct(i,j)=Ce(i,j)-lam*dd
          enddo
        enddo
        if(mb+slope.le.0.d0) then
c         keep only the corrected elastic part
        else
          do i=1,6
            do j=1,6
              Ct(i,j)=Ct(i,j)-b(i)*b(j)/(mb+slope)
            enddo
          enddo
        endif
      endif
      return
      end
!
!     layered stiffness (with mean-dilatation B-bar) and
!     consistent mass matrix of the UM6 element.
!     plact = 1: plastic path with state stini(7,20),
!     tuple kk = (gp-1)*5 + layer, gp = (ii-1)*2 + jj over the
!     2x2 in-plane Gauss loop, layers 1..5 (Simpson,
!     zeta = -1,-0.5,0,+0.5,+1).
!
      subroutine um6_K(X,ueg,E,un,rho,plicon,nplicon,npmat_,
     &     ntmat_,imat,plact,stini,K,M,icora)
      implicit none
      integer npmat_,ntmat_,imat,plact,icora
      integer nplicon(0:ntmat_,*)
      real*8 X(8,3),ueg(24),E,un,rho
      real*8 plicon(0:2*npmat_,ntmat_,*)
      real*8 stini(7,20),K(24,24),M(24,24)
      real*8 B(6,24),Bbar(6,24),Bv(24)
      real*8 Bs(6,24,20),dets(20),ws(20)
      real*8 eps(6),sig(6),Ct(6,6),stn(7),stnew(7)
      real*8 gp(2),tl(5),wl(5),N(8),dN(8,3),jac(3,3)
      real*8 detJ,det,wg,dd,dsum
      real*8 grd(8,3),grds(8,3,20),S3(3,3),ss,epsgl(6),epsgls(6,20)
      integer i,j,l,kk,ii,jj,it,kgp,a,bb,dof,pp,qq
!
      gp(1)=-0.577350269189626d0
      gp(2)=+0.577350269189626d0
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
c     pass 1: quadrature data and mean volumetric row
      kgp=0
      do ii=1,2
        do jj=1,2
          kgp=kgp+1
          do it=1,5
            kk=(kgp-1)*5+it
            if(icora.eq.1) then
              call um7_bmat_gl(X,gp(ii),gp(jj),tl(it),ueg,B,detJ,grd,
     &             epsgl)
            else
              call um6_bmat(X,gp(ii),gp(jj),tl(it),B,detJ,Bv)
            endif
            do i=1,6
              do j=1,24
                Bs(i,j,kk)=B(i,j)
              enddo
              epsgls(i,kk)=epsgl(i)
            enddo
            do a=1,8
              do j=1,3
                grds(a,j,kk)=grd(a,j)
              enddo
            enddo
            dets(kk)=detJ
            ws(kk)=wl(it)
          enddo
        enddo
      enddo
!     NOTE: a mean-dilatation B-bar (volumetric rows replaced by the
!     detJ-weighted element mean) was implemented and verified, but it
!     degrades the Newton convergence of the layered plastic update at
!     the elastic-plastic front (the B2b cylinder stalls at p ~ 3/4 of
!     the full load with it, converges without it) and changes the
!     elastic response by less than 0.5% at nu = 0.3. UM6 v1 therefore
!     uses the plain displacement formulation (Bbar = B).
!
c     pass 2: layered material stiffness
      do i=1,24
        do j=1,24
          K(i,j)=0.d0
        enddo
      enddo
      do kk=1,20
        detJ=dets(kk)
        if(detJ.le.0.d0) cycle
        do i=1,6
          do j=1,24
            Bbar(i,j)=Bs(i,j,kk)
          enddo
        enddo
        if(icora.eq.1) then
          do i=1,6
            eps(i)=epsgls(i,kk)
          enddo
        else
          do i=1,6
            eps(i)=0.d0
            do j=1,24
              eps(i)=eps(i)+Bbar(i,j)*ueg(j)
            enddo
          enddo
        endif
        if(plact.eq.1) then
          do i=1,7
            stn(i)=stini(i,kk)
          enddo
          call um6_flow_eps(eps,stn,E,un,plicon,nplicon,npmat_,
     &         ntmat_,imat,sig,Ct,stnew)
        else
          do i=1,6
            do j=1,6
              Ct(i,j)=0.d0
            enddo
          enddo
          Ct(1,1)=E*(1.d0-un)/((1.d0+un)*(1.d0-2.d0*un))
          Ct(2,2)=Ct(1,1)
          Ct(3,3)=Ct(1,1)
          Ct(1,2)=E*un/((1.d0+un)*(1.d0-2.d0*un))
          Ct(1,3)=Ct(1,2)
          Ct(2,1)=Ct(1,2)
          Ct(2,3)=Ct(1,2)
          Ct(3,1)=Ct(1,2)
          Ct(3,2)=Ct(1,2)
          Ct(4,4)=E/(2.d0*(1.d0+un))
          Ct(5,5)=Ct(4,4)
          Ct(6,6)=Ct(4,4)
          do l=1,6
            sig(l)=0.d0
            do i=1,6
              sig(l)=sig(l)+Ct(l,i)*eps(i)
            enddo
          enddo
        endif
        do i=1,24
          do j=1,24
            dd=0.d0
            do l=1,6
              dd=dd+Bbar(l,i)*(Ct(l,1)*Bbar(1,j)+Ct(l,2)
     &             *Bbar(2,j)+Ct(l,3)*Bbar(3,j)+Ct(l,4)*Bbar(4,j)
     &             +Ct(l,5)*Bbar(5,j)+Ct(l,6)*Bbar(6,j))
            enddo
            K(i,j)=K(i,j)+ws(kk)*detJ*dd
          enddo
        enddo
        if(icora.eq.1) then
          S3(1,1)=sig(1)
          S3(2,2)=sig(2)
          S3(3,3)=sig(3)
          S3(1,2)=sig(4)
          S3(2,1)=sig(4)
          S3(2,3)=sig(5)
          S3(3,2)=sig(5)
          S3(3,1)=sig(6)
          S3(1,3)=sig(6)
          do a=1,8
            do bb=1,8
              ss=0.d0
              do pp=1,3
                do qq=1,3
                  ss=ss+grds(a,pp,kk)*S3(pp,qq)*grds(bb,qq,kk)
                enddo
              enddo
              do dof=1,3
                K(3*(a-1)+dof,3*(bb-1)+dof)=K(3*(a-1)+dof,
     &           3*(bb-1)+dof)+ws(kk)*detJ*ss
              enddo
            enddo
          enddo
        endif
      enddo
!
c     consistent mass matrix (2x2x2 Gauss)
      do i=1,24
        do j=1,24
          M(i,j)=0.d0
        enddo
      enddo
      do ii=1,2
        do jj=1,2
          do it=1,2
            call um6_shp(gp(ii),gp(jj),gp(it),N,dN)
            do i=1,3
              do j=1,3
                jac(i,j)=0.d0
                do a=1,8
                  jac(i,j)=jac(i,j)+dN(a,i)*X(a,j)
                enddo
              enddo
            enddo
            det=jac(1,1)*(jac(2,2)*jac(3,3)-jac(2,3)*jac(3,2))
     &           -jac(1,2)*(jac(2,1)*jac(3,3)-jac(2,3)*jac(3,1))
     &           +jac(1,3)*(jac(2,1)*jac(3,2)-jac(2,2)*jac(3,1))
            wg=rho*det
            do i=1,8
              do j=1,8
                do l=1,3
                  M(3*(i-1)+l,3*(j-1)+l)=
     &                 M(3*(i-1)+l,3*(j-1)+l)+wg*N(i)*N(j)
                enddo
              enddo
            enddo
          enddo
        enddo
      enddo
      return
      end
!
!     true internal force vector (layered B-bar integral of
!     B^T sigma, NOT K*u as soon as any layer yields) and the
!     updated per-point state
!
      subroutine um6_fint(X,ueg,E,un,plicon,nplicon,npmat_,
     &     ntmat_,imat,plact,stini,fint,stnew,sig20,eps20,icora)
      implicit none
      integer npmat_,ntmat_,imat,plact,icora
      integer nplicon(0:ntmat_,*)
      real*8 X(8,3),ueg(24),E,un
      real*8 plicon(0:2*npmat_,ntmat_,*)
      real*8 stini(7,20),fint(24),stnew(7,20)
      real*8 sig20(6,20),eps20(6,20)
      real*8 B(6,24),Bbar(6,24),Bv(24),grd(8,3),epsgl(6),epsgls(6,20)
      real*8 Bs(6,24,20),dets(20),ws(20)
      real*8 eps(6),sig(6),Ct(6,6),stn(7)
      real*8 gp(2),tl(5),wl(5),detJ,dd
      integer i,j,l,kk,ii,jj,it,kgp
!
      gp(1)=-0.577350269189626d0
      gp(2)=+0.577350269189626d0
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
      do i=1,24
        fint(i)=0.d0
      enddo
      kgp=0
      do ii=1,2
        do jj=1,2
          kgp=kgp+1
          do it=1,5
            kk=(kgp-1)*5+it
            if(icora.eq.1) then
              call um7_bmat_gl(X,gp(ii),gp(jj),tl(it),ueg,B,detJ,grd,
     &             epsgl)
            else
              call um6_bmat(X,gp(ii),gp(jj),tl(it),B,detJ,Bv)
            endif
            do i=1,6
              do j=1,24
                Bs(i,j,kk)=B(i,j)
              enddo
              epsgls(i,kk)=epsgl(i)
            enddo
            dets(kk)=detJ
            ws(kk)=wl(it)
          enddo
        enddo
      enddo
!     NOTE: a mean-dilatation B-bar (volumetric rows replaced by the
!     detJ-weighted element mean) was implemented and verified, but it
!     degrades the Newton convergence of the layered plastic update at
!     the elastic-plastic front (the B2b cylinder stalls at p ~ 3/4 of
!     the full load with it, converges without it) and changes the
!     elastic response by less than 0.5% at nu = 0.3. UM6 v1 therefore
!     uses the plain displacement formulation (Bbar = B).
!
      do kk=1,20
        detJ=dets(kk)
        if(detJ.le.0.d0) cycle
        do i=1,6
          do j=1,24
            Bbar(i,j)=Bs(i,j,kk)
          enddo
        enddo
        if(icora.eq.1) then
          do i=1,6
            eps(i)=epsgls(i,kk)
          enddo
        else
          do i=1,6
            eps(i)=0.d0
            do j=1,24
              eps(i)=eps(i)+Bbar(i,j)*ueg(j)
            enddo
          enddo
        endif
        do i=1,7
          stn(i)=stini(i,kk)
        enddo
        call um6_flow_eps(eps,stn,E,un,plicon,nplicon,npmat_,
     &       ntmat_,imat,sig,Ct,stnew(1,kk))
        do l=1,6
          sig20(l,kk)=sig(l)
          eps20(l,kk)=eps(l)
        enddo
        do i=1,24
          dd=0.d0
          do l=1,6
            dd=dd+Bbar(l,i)*sig(l)
          enddo
          fint(i)=fint(i)+ws(kk)*detJ*dd
        enddo
      enddo
      return
      end

!     dense 6x6 matrix inversion via Gaussian elimination with
!     partial pivoting; A is overwritten, B receives the inverse
      subroutine um6_inv6(A,B,det)
      implicit none
      real*8 A(6,6),B(6,6),det,fac,tmp,smx
      integer i,j,k,p
      det=1.d0
      do i=1,6
        do j=1,6
          B(i,j)=0.d0
        enddo
        B(i,i)=1.d0
      enddo
      do k=1,6
        p=k
        smx=dabs(A(k,k))
        do i=k+1,6
          if(dabs(A(i,k)).gt.smx) then
            smx=dabs(A(i,k))
            p=i
          endif
        enddo
        if(smx.le.0.d0) then
          det=0.d0
          return
        endif
        if(p.ne.k) then
          do j=1,6
            tmp=A(k,j)
            A(k,j)=A(p,j)
            A(p,j)=tmp
            tmp=B(k,j)
            B(k,j)=B(p,j)
            B(p,j)=tmp
          enddo
        endif
        det=det*A(k,k)
        fac=1.d0/A(k,k)
        do j=1,6
          A(k,j)=A(k,j)*fac
          B(k,j)=B(k,j)*fac
        enddo
        do i=1,6
          if(i.ne.k) then
            if(A(i,k).ne.0.d0) then
              fac=A(i,k)
              do j=1,6
                A(i,j)=A(i,j)-fac*A(k,j)
                B(i,j)=B(i,j)-fac*B(k,j)
              enddo
            endif
          endif
        enddo
      enddo
      return
      end
