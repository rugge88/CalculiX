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
!     B-matrix with MITC4+ assumed membrane rows
!
      subroutine um7_bmat_ans(X,xi,eta,zet,B,detJ,Bv)
      implicit none
      real*8 X(8,3),xi,eta,zet,B(6,24),detJ,Bv(24)
      real*8 Xq(4,3),gam(4),ET(3,12,4),bm(3,24)
      integer i,d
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
      call um4_Bm(Xq,ET,xi,eta,bm)
!
!     map the shell membrane matrix bm(3,24) (6 dof/node, translations
!     in 6*(i-1)+1..3) onto the hex dofs: u_quad(i) = 0.5*(u_i+u_{i+4}).
!     um4_Bm returns cartesian membrane strains (xx,yy,gxy) directly.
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
      end
!
!     layered stiffness and consistent mass matrix of the UM7 element
!     (same quadrature and plastic path as um6_K, with the ANS membrane
!     B-matrix)
!
      subroutine um7_K(X,ueg,E,un,rho,plicon,nplicon,npmat_,
     &     ntmat_,imat,plact,stini,K,M)
      implicit none
      integer npmat_,ntmat_,imat,plact
      integer nplicon(0:ntmat_,*)
      real*8 X(8,3),ueg(24),E,un,rho
      real*8 plicon(0:2*npmat_,ntmat_,*)
      real*8 stini(7,20),K(24,24),M(24,24)
      real*8 B(6,24),Bv(24)
      real*8 Bs(6,24,20),dets(20),ws(20)
      real*8 eps(6),sig(6),Ct(6,6),stn(7),stnew(7)
      real*8 gp(2),tl(5),wl(5),N(8),dN(8,3),jac(3,3)
      real*8 detJ,det,wg,dd
      integer i,j,l,kk,ii,jj,it,kgp,a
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
            call um7_bmat_ans(X,gp(ii),gp(jj),tl(it),B,detJ,Bv)
            do i=1,6
              do j=1,24
                Bs(i,j,kk)=B(i,j)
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
        do i=1,6
          eps(i)=0.d0
          do j=1,24
            eps(i)=eps(i)+Bs(i,j,kk)*ueg(j)
          enddo
        enddo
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
     &     ntmat_,imat,plact,stini,fint,stnew)
      implicit none
      integer npmat_,ntmat_,imat,plact
      integer nplicon(0:ntmat_,*)
      real*8 X(8,3),ueg(24),E,un
      real*8 plicon(0:2*npmat_,ntmat_,*)
      real*8 stini(7,20),fint(24),stnew(7,20)
      real*8 B(6,24),Bv(24)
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
            call um7_bmat_ans(X,gp(ii),gp(jj),tl(it),B,detJ,Bv)
            do i=1,6
              do j=1,24
                Bs(i,j,kk)=B(i,j)
              enddo
            enddo
            dets(kk)=detJ
            ws(kk)=wl(it)
          enddo
        enddo
      enddo
      do kk=1,20
        detJ=dets(kk)
        if(detJ.le.0.d0) cycle
        do i=1,6
          eps(i)=0.d0
          do j=1,24
            eps(i)=eps(i)+Bs(i,j,kk)*ueg(j)
          enddo
        enddo
        do i=1,7
          stn(i)=stini(i,kk)
        enddo
        call um6_flow_eps(eps,stn,E,un,plicon,nplicon,npmat_,
     &       ntmat_,imat,sig,Ct,stnew(1,kk))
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
