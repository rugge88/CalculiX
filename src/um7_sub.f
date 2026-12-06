!
!     UM7 continuum-shell element subroutines:
!     UM6 kinematics + MITC4+ assumed membrane strain (Ko, Lee & Bathe
!     2016) on the mid-surface quad, replacing the compatible membrane
!     rows (xx, yy, xy) of the trilinear hex B-matrix. Transverse shear
!     and thickness strain stay compatible. Purely kinematic change:
!     the layered 3D J2 flow-theory update (um6_flow_eps) and the
!     *DEPVAR 7 state layout of UM6 are reused unchanged.
!     Prototype gate: Cook N=16 tip uy = 22.52 (see
!     test/um4/verify_um7_mitc4p.py and UM7_IMPLEMENTATION_PLAN.md).
!
!     B-matrix with MITC4+ assumed membrane rows.
!     Two paths, switched on the mid-surface quad normal nrm at the
!     element center:
!     - |nrm_z| ~ 1 (flat horizontal shell): um4_Bm output used directly
!       as global xx,yy,gxy (validated: Cook N=16 = 22.5174);
!     - otherwise (warped/curved): local orthonormal frame
!       e1=g1/|g1|, e2=nrm x e1, e3=nrm at (xi,eta) on the mid-surface
!       quad; compatible B rotated to local (Bl = T B), membrane rows
!       (1,2,4) replaced by the MITC4+ assumed strain converted with the
!       um4w convention (Tm from the duals at (xi,eta)), rotated back
!       (B = T^T Bl). Validated on the elastic B2b cylinder.
!
      subroutine um7_bmat_ans(X,xi,eta,zet,B,detJ,Bv)
      implicit none
      real*8 X(8,3),xi,eta,zet,B(6,24),detJ,Bv(24)
      real*8 Xq(4,3),gam(4),ET(3,12,4),EAB(3,12),bm(3,24)
      real*8 dNr(4),dNs(4),g1(3),g2(3),c(3),nrm(3)
      real*8 At(3,3),Bt(3,3),Ainv(3,3),det
      real*8 E(3,3),T(6,6),Tinv(6,6),Bl(6,24)
      real*8 ga1,ga2,gb1,gb2,Tm(3,3)
      real*8 e1v(3),e2v(3),e3v(3)
      real*8 e1,e2,e3
      integer i,j,d,n,ia,ib
      logical warped
!
      call um6_bmat(X,xi,eta,zet,B,detJ,Bv)
!
!     mid-surface quad of the hex
      do i=1,4
        do d=1,3
          Xq(i,d)=0.5d0*(X(i,d)+X(i+4,d))
        enddo
      enddo
      call um4_center(Xq,gam)
      call um4_tri_et(Xq,gam,ET)
!
!     quad normal at the center decides the path
      dNr(1)=-0.25d0
      dNr(2)=+0.25d0
      dNr(3)=+0.25d0
      dNr(4)=-0.25d0
      dNs(1)=-0.25d0
      dNs(2)=-0.25d0
      dNs(3)=+0.25d0
      dNs(4)=+0.25d0
      do d=1,3
        g1(d)=0.d0
        g2(d)=0.d0
        do i=1,4
          g1(d)=g1(d)+dNr(i)*Xq(i,d)
          g2(d)=g2(d)+dNs(i)*Xq(i,d)
        enddo
      enddo
      call um4_cross(g1,g2,c)
      det=dsqrt(c(1)*c(1)+c(2)*c(2)+c(3)*c(3))
      warped = dabs(c(3)/det).lt.0.9999d0
!
      if(.not.warped) then
!     flat path: um4_Bm output directly as global xx,yy,gxy
        call um4_Bm(Xq,ET,xi,eta,bm)
        do i=1,4
          do d=1,3
            B(1,3*(i-1)+d)=0.5d0*bm(1,6*(i-1)+d)
            B(1,3*(i+3)+d)=0.5d0*bm(1,6*(i-1)+d)
            B(2,3*(i-1)+d)=0.5d0*bm(2,6*(i-1)+d)
            B(2,3*(i+3)+d)=0.5d0*bm(2,6*(i-1)+d)
            B(4,3*(i-1)+d)=0.5d0*bm(3,6*(i-1)+d)
            B(4,3*(i+3)+d)=0.5d0*bm(3,6*(i-1)+d)
          enddo
        enddo
        return
      endif
!
!     warped path: local frame and duals at (xi,eta)
      dNr(1)=-0.25d0*(1.d0-eta)
      dNr(2)=+0.25d0*(1.d0-eta)
      dNr(3)=+0.25d0*(1.d0+eta)
      dNr(4)=-0.25d0*(1.d0+eta)
      dNs(1)=-0.25d0*(1.d0-xi)
      dNs(2)=-0.25d0*(1.d0+xi)
      dNs(3)=+0.25d0*(1.d0+xi)
      dNs(4)=+0.25d0*(1.d0-xi)
      do d=1,3
        g1(d)=0.d0
        g2(d)=0.d0
        do i=1,4
          g1(d)=g1(d)+dNr(i)*Xq(i,d)
          g2(d)=g2(d)+dNs(i)*Xq(i,d)
        enddo
      enddo
      call um4_cross(g1,g2,c)
      det=dsqrt(c(1)*c(1)+c(2)*c(2)+c(3)*c(3))
      do d=1,3
        nrm(d)=c(d)/det
        e3v(d)=nrm(d)
      enddo
      det=dsqrt(g1(1)*g1(1)+g1(2)*g1(2)+g1(3)*g1(3))
      do d=1,3
        e1v(d)=g1(d)/det
      enddo
      call um4_cross(e3v,e1v,e2v)
      do d=1,3
        E(d,1)=e1v(d)
        E(d,2)=e2v(d)
        E(d,3)=e3v(d)
      enddo
      do d=1,3
        At(d,1)=g1(d)
        At(d,2)=g2(d)
        At(d,3)=nrm(d)
      enddo
      do d=1,3
        do i=1,3
          Bt(d,i)=At(i,d)
        enddo
      enddo
      call um4_inv3(Bt,Ainv,det)
!     duals g~^1, g~^2 = columns 1,2 of Ainv; local components
      ga1=Ainv(1,1)*e1v(1)+Ainv(2,1)*e1v(2)+Ainv(3,1)*e1v(3)
      ga2=Ainv(1,2)*e1v(1)+Ainv(2,2)*e1v(2)+Ainv(3,2)*e1v(3)
      gb1=Ainv(1,1)*e2v(1)+Ainv(2,1)*e2v(2)+Ainv(3,1)*e2v(3)
      gb2=Ainv(1,2)*e2v(1)+Ainv(2,2)*e2v(2)+Ainv(3,2)*e2v(3)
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
!     assumed covariant membrane strain at (xi,eta)
      do n=1,12
        do i=1,3
          EAB(i,n)=0.25d0*(ET(i,n,1)+ET(i,n,2)+ET(i,n,3)+ET(i,n,4))
     &            +0.5d0*(ET(i,n,4)-ET(i,n,3))*xi
     &            +0.5d0*(ET(i,n,2)-ET(i,n,1))*eta
        enddo
      enddo
!
!     strain rotation global->local: eps_l = T eps_g with E(d,i)=e_i(d)
!     (d-th global component of the i-th local axis); inverse rotation
!     is T(Q^T), not T^T, because engineering shear components carry
!     the factor 2 (T is not orthogonal in the standard metric)
      do i=1,3
        do j=1,3
          T(i,j)=E(j,i)*E(j,i)
          Tinv(i,j)=E(i,j)*E(i,j)
        enddo
        T(i,4)=E(1,i)*E(2,i)
        T(i,5)=E(2,i)*E(3,i)
        T(i,6)=E(3,i)*E(1,i)
        Tinv(i,4)=E(i,1)*E(i,2)
        Tinv(i,5)=E(i,2)*E(i,3)
        Tinv(i,6)=E(i,3)*E(i,1)
      enddo
      do j=1,3
        T(4,j)=2.d0*E(j,1)*E(j,2)
        T(5,j)=2.d0*E(j,2)*E(j,3)
        T(6,j)=2.d0*E(j,3)*E(j,1)
        Tinv(4,j)=2.d0*E(1,j)*E(2,j)
        Tinv(5,j)=2.d0*E(2,j)*E(3,j)
        Tinv(6,j)=2.d0*E(3,j)*E(1,j)
      enddo
      T(4,4)=E(1,1)*E(2,2)+E(2,1)*E(1,2)
      T(4,5)=E(2,1)*E(3,2)+E(3,1)*E(2,2)
      T(4,6)=E(3,1)*E(1,2)+E(1,1)*E(3,2)
      T(5,4)=E(1,2)*E(2,3)+E(2,2)*E(1,3)
      T(5,5)=E(2,2)*E(3,3)+E(3,2)*E(2,3)
      T(5,6)=E(3,2)*E(1,3)+E(1,2)*E(3,3)
      T(6,4)=E(1,3)*E(2,1)+E(2,3)*E(1,1)
      T(6,5)=E(2,3)*E(3,1)+E(3,3)*E(2,1)
      T(6,6)=E(3,3)*E(1,1)+E(1,3)*E(3,1)
      Tinv(4,4)=E(1,1)*E(2,2)+E(1,2)*E(2,1)
      Tinv(4,5)=E(1,2)*E(2,3)+E(1,3)*E(2,2)
      Tinv(4,6)=E(1,3)*E(2,1)+E(1,1)*E(2,3)
      Tinv(5,4)=E(2,1)*E(3,2)+E(2,2)*E(3,1)
      Tinv(5,5)=E(2,2)*E(3,3)+E(2,3)*E(3,2)
      Tinv(5,6)=E(2,3)*E(3,1)+E(2,1)*E(3,3)
      Tinv(6,4)=E(3,1)*E(1,2)+E(3,2)*E(1,1)
      Tinv(6,5)=E(3,2)*E(1,3)+E(3,3)*E(1,2)
      Tinv(6,6)=E(3,3)*E(1,1)+E(3,1)*E(1,3)
!
!     compatible B in local axes
      do i=1,6
        do n=1,24
          Bl(i,n)=0.d0
          do ia=1,6
            Bl(i,n)=Bl(i,n)+T(i,ia)*B(ia,n)
          enddo
        enddo
      enddo
!
!     replace membrane rows (local 1=xx, 2=yy, 4=gxy) by Tm @ EAB,
!     mapped quad dof n=3*(i-1)+d -> hex dofs with u_quad=0.5(u_i+u_{i+4})
      do i=1,4
        do d=1,3
          n=3*(i-1)+d
          e1=0.d0
          e2=0.d0
          e3=0.d0
          do ia=1,3
            e1=e1+Tm(1,ia)*EAB(ia,n)
            e2=e2+Tm(2,ia)*EAB(ia,n)
            e3=e3+Tm(3,ia)*EAB(ia,n)
          enddo
          Bl(1,3*(i-1)+d)=0.5d0*e1
          Bl(1,3*(i+3)+d)=0.5d0*e1
          Bl(2,3*(i-1)+d)=0.5d0*e2
          Bl(2,3*(i+3)+d)=0.5d0*e2
          Bl(4,3*(i-1)+d)=0.5d0*e3
          Bl(4,3*(i+3)+d)=0.5d0*e3
        enddo
      enddo
!
!     back to global axes: B = Tinv Bl (Tinv = T(Q^T) = T^-1)
      do i=1,6
        do n=1,24
          Bv(n)=0.d0
          do ia=1,6
            Bv(n)=Bv(n)+Tinv(i,ia)*Bl(ia,n)
          enddo
          B(i,n)=Bv(n)
        enddo
      enddo
      return
      end
!
!     layered stiffness and consistent mass matrix of the UM7 element
!     (same quadrature and plastic path as um6_K, with the ANS membrane
!     B-matrix)
!
      subroutine um7_K(X,ueg,E,un,rho,plicon,nplicon,npmat_,
     &     ntmat_,imat,plact,stini,K,M,icora)
      implicit none
      integer npmat_,ntmat_,imat,plact,icora
      integer nplicon(0:ntmat_,*)
      real*8 X(8,3),ueg(24),E,un,rho
      real*8 plicon(0:2*npmat_,ntmat_,*)
      real*8 stini(7,20),K(24,24),M(24,24)
      real*8 B(6,24),Bv(24)
      real*8 Bs(6,24,20),dets(20),ws(20)
      real*8 eps(6),sig(6),Ct(6,6),stn(7),stnew(7)
      real*8 gp(2),tl(5),wl(5),N(8),dN(8,3),jac(3,3)
      real*8 detJ,det,wg,dd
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
              call um7_bmat_ans(X,gp(ii),gp(jj),tl(it),B,detJ,Bv)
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
!
      do i=1,24
        do j=1,24
          K(i,j)=0.d0
        enddo
      enddo
      do kk=1,20
        detJ=dets(kk)
        if(detJ.le.0.d0) cycle
        if(icora.eq.1) then
          do i=1,6
            eps(i)=epsgls(i,kk)
          enddo
        else
          do i=1,6
            eps(i)=0.d0
            do j=1,24
              eps(i)=eps(i)+Bs(i,j,kk)*ueg(j)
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
              dd=dd+Bs(l,i,kk)*(Ct(l,1)*Bs(1,j,kk)+Ct(l,2)
     &             *Bs(2,j,kk)+Ct(l,3)*Bs(3,j,kk)+Ct(l,4)
     &             *Bs(4,j,kk)+Ct(l,5)*Bs(5,j,kk)+Ct(l,6)
     &             *Bs(6,j,kk))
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
!     true internal force vector (layered integral of B_ans^T sigma)
!     and updated per-point state
!
      subroutine um7_fint(X,ueg,E,un,plicon,nplicon,npmat_,
     &     ntmat_,imat,plact,stini,fint,stnew,sig20,eps20,icora)
      implicit none
      integer npmat_,ntmat_,imat,plact,icora
      integer nplicon(0:ntmat_,*)
      real*8 X(8,3),ueg(24),E,un
      real*8 plicon(0:2*npmat_,ntmat_,*)
      real*8 stini(7,20),fint(24),stnew(7,20)
      real*8 sig20(6,20),eps20(6,20)
      real*8 B(6,24),Bv(24),grd(8,3),epsgl(6),epsgls(6,20)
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
              call um7_bmat_ans(X,gp(ii),gp(jj),tl(it),B,detJ,Bv)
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
      do kk=1,20
        detJ=dets(kk)
        if(detJ.le.0.d0) cycle
        if(icora.eq.1) then
          do i=1,6
            eps(i)=epsgls(i,kk)
          enddo
        else
          do i=1,6
            eps(i)=0.d0
            do j=1,24
              eps(i)=eps(i)+Bs(i,j,kk)*ueg(j)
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
            dd=dd+Bs(l,i,kk)*sig(l)
          enddo
          fint(i)=fint(i)+ws(kk)*detJ*dd
        enddo
      enddo
      return
      end

!     TL Green-Lagrange mode (NLGEOM for solids, like native C3D8 and
!     Unical solid-shells): reference geometry X0, F = I + G(u),
!     E = 0.5(F^T F - I), Bgl = dE/du (engineering shear rows).
!
      subroutine um7_bmat_gl(X0,xi,eta,zet,ueg,Bgl,detJ,grd,epsgl)
      implicit none
      real*8 X0(8,3),xi,eta,zet,ueg(24),Bgl(6,24),detJ,grd(8,3),epsgl(6)
      real*8 N(8),dN(8,3),jac(3,3),invJ(3,3),det
      real*8 grad(8,3),FF(3,3),GG(3,3)
      integer i,j,k,a,d,m
!
      call um6_shp(xi,eta,zet,N,dN)
      do i=1,3
        do j=1,3
          jac(i,j)=0.d0
          do a=1,8
            jac(i,j)=jac(i,j)+dN(a,i)*X0(a,j)
          enddo
        enddo
      enddo
      det=jac(1,1)*(jac(2,2)*jac(3,3)-jac(2,3)*jac(3,2))
     &   -jac(1,2)*(jac(2,1)*jac(3,3)-jac(2,3)*jac(3,1))
     &   +jac(1,3)*(jac(2,1)*jac(3,2)-jac(2,2)*jac(3,1))
      invJ(1,1)=(jac(2,2)*jac(3,3)-jac(2,3)*jac(3,2))/det
      invJ(1,2)=(jac(1,3)*jac(3,2)-jac(1,2)*jac(3,3))/det
      invJ(1,3)=(jac(1,2)*jac(2,3)-jac(1,3)*jac(2,2))/det
      invJ(2,1)=(jac(2,3)*jac(3,1)-jac(2,1)*jac(3,3))/det
      invJ(2,2)=(jac(1,1)*jac(3,3)-jac(1,3)*jac(3,1))/det
      invJ(2,3)=(jac(1,3)*jac(2,1)-jac(1,1)*jac(2,3))/det
      invJ(3,1)=(jac(2,1)*jac(3,2)-jac(2,2)*jac(3,1))/det
      invJ(3,2)=(jac(1,2)*jac(3,1)-jac(1,1)*jac(3,2))/det
      invJ(3,3)=(jac(1,1)*jac(2,2)-jac(1,2)*jac(2,1))/det
      detJ=det
      do a=1,8
        do j=1,3
          grad(a,j)=0.d0
          do k=1,3
            grad(a,j)=grad(a,j)+invJ(j,k)*dN(a,k)
          enddo
        enddo
      enddo
      do i=1,3
        do j=1,3
          GG(i,j)=0.d0
          do a=1,8
            GG(i,j)=GG(i,j)+grad(a,j)*ueg(3*(a-1)+i)
          enddo
          FF(i,j)=GG(i,j)
        enddo
        FF(i,i)=FF(i,i)+1.d0
      enddo
!     dE_mn/du_{a,d} = 0.5 (g_{a,m} F_{d,n} + F_{d,m} g_{a,n})
      do a=1,8
        do d=1,3
          m=3*(a-1)+d
          Bgl(1,m)=grad(a,1)*FF(d,1)
          Bgl(2,m)=grad(a,2)*FF(d,2)
          Bgl(3,m)=grad(a,3)*FF(d,3)
          Bgl(4,m)=grad(a,1)*FF(d,2)+FF(d,1)*grad(a,2)
          Bgl(5,m)=grad(a,2)*FF(d,3)+FF(d,2)*grad(a,3)
          Bgl(6,m)=grad(a,3)*FF(d,1)+FF(d,3)*grad(a,1)
        enddo
      enddo
      do a=1,8
        do j=1,3
          grd(a,j)=grad(a,j)
        enddo
      enddo
!     Green-Lagrange strain E = 0.5(F^T F - I), engineering shear rows
      epsgl(1)=0.d0
      epsgl(2)=0.d0
      epsgl(3)=0.d0
      epsgl(4)=0.d0
      epsgl(5)=0.d0
      epsgl(6)=0.d0
      do k=1,3
        epsgl(1)=epsgl(1)+FF(k,1)*FF(k,1)
        epsgl(2)=epsgl(2)+FF(k,2)*FF(k,2)
        epsgl(3)=epsgl(3)+FF(k,3)*FF(k,3)
        epsgl(4)=epsgl(4)+FF(k,1)*FF(k,2)
        epsgl(5)=epsgl(5)+FF(k,2)*FF(k,3)
        epsgl(6)=epsgl(6)+FF(k,3)*FF(k,1)
      enddo
      epsgl(1)=0.5d0*(epsgl(1)-1.d0)
      epsgl(2)=0.5d0*(epsgl(2)-1.d0)
      epsgl(3)=0.5d0*(epsgl(3)-1.d0)
      return
      end
