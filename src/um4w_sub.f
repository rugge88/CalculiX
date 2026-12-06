!     CalculiX - A 3-dimensional finite element program
!              Copyright (C) 1998-2015 Guido Dhondt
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
!     warped-geometry (curved) kernel for the UM4/UM4C shell element
!
!     continuum mechanics based covariant shell formulation,
!     cf. Ko, Lee & Bathe 2016, Eqs. (1)-(7):
!     x(r,s,t) = sum(hi*xi) + (t/2)*h*sum(hi*Vn_i)
!     u(r,s,t) = sum(hi*ui) + (t/2)*h*sum(hi*(wi x Vn_i))
!     dof per node: [ux,uy,uz, wx,wy,wz] in the GLOBAL frame
!     (w = rotation vector; the drilling component along Vn_i is
!     restrained by an artificial stiffness)
!
!     mitcmem = .true. : MITC4+ assumed membrane strain
!     mitcmem = .false.: displacement-based membrane (MITC4)
!
!     shape functions at (r,s)
      module um4w_mod
      real*8, allocatable :: xnav(:,:)
      integer :: um4w_nk = 0
      logical :: um4w_done = .false.
      save
      end module
!
!     rotate the shared nodal directors xnav into (idir=1) or back
!     from (idir=0) a local element frame tm (for the corotational
!     NLGEOM path of UM4/UM5)
      SUBROUTINE um4w_rotxnav(tm,idir)
      USE um4w_mod
      IMPLICIT NONE
      REAL*8 tm(3,3),xn(3)
      INTEGER idir,n,k
      if(.not.um4w_done) return
      do n=1,um4w_nk
        do k=1,3
          xn(k)=xnav(k,n)
        enddo
        if(idir.eq.1) then
          do k=1,3
            xnav(k,n)=tm(k,1)*xn(1)+tm(k,2)*xn(2)+tm(k,3)*xn(3)
          enddo
        else
          do k=1,3
            xnav(k,n)=tm(1,k)*xn(1)+tm(2,k)*xn(2)+tm(3,k)*xn(3)
          enddo
        endif
      enddo
      RETURN
      END
!
      SUBROUTINE um4w_shp(r,s,Nrs,dNr,dNs)
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: r,s
      REAL*8, INTENT(OUT) :: Nrs(4),dNr(4),dNs(4)
      Nrs(1)=0.25d0*(1.d0-r)*(1.d0-s)
      Nrs(2)=0.25d0*(1.d0+r)*(1.d0-s)
      Nrs(3)=0.25d0*(1.d0+r)*(1.d0+s)
      Nrs(4)=0.25d0*(1.d0-r)*(1.d0+s)
      dNr(1)=-0.25d0*(1.d0-s)
      dNr(2)=+0.25d0*(1.d0-s)
      dNr(3)=+0.25d0*(1.d0+s)
      dNr(4)=-0.25d0*(1.d0+s)
      dNs(1)=-0.25d0*(1.d0-r)
      dNs(2)=-0.25d0*(1.d0+r)
      dNs(3)=+0.25d0*(1.d0+r)
      dNs(4)=+0.25d0*(1.d0-r)
      RETURN
      END
!
!     skew matrix S with (w x V)_k = sum_l S(k,l)*w_l
      SUBROUTINE um4w_crossmat(v1,v2,v3,S)
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: v1,v2,v3
      REAL*8, INTENT(OUT) :: S(3,3)
      S(1,1)=0.d0
      S(1,2)=+v3
      S(1,3)=-v2
      S(2,1)=-v3
      S(2,2)=0.d0
      S(2,3)=+v1
      S(3,1)=+v2
      S(3,2)=-v1
      S(3,3)=0.d0
      RETURN
      END
!
!     displacement-based covariant membrane strain coefficients
!     rows: [e11, e12, e22]; columns: 12 translational dof
      SUBROUTINE um4w_dmem(g1,g2,dNr,dNs,Eab)
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: g1(3),g2(3),dNr(4),dNs(4)
      REAL*8, INTENT(OUT) :: Eab(3,12)
      INTEGER :: i,k
      do k=1,3
        do i=1,12
          Eab(k,i)=0.d0
        enddo
      enddo
      do i=1,4
        do k=1,3
          Eab(1,3*(i-1)+k)=dNr(i)*g1(k)
          Eab(2,3*(i-1)+k)=dNs(i)*g2(k)
          Eab(3,3*(i-1)+k)=0.5d0*(dNs(i)*g1(k)+dNr(i)*g2(k))
        enddo
      enddo
      RETURN
      END
!
!     bending strain coefficients e^b1 (Eq. 6c) and e^b2 (Eq. 6d)
!     rows: [e11, e12, e22]; columns: all 24 dof
!     translations of node i: cols 6*(i-1)+1..3
!     rotations of node i:    cols 6*(i-1)+4..6
      SUBROUTINE um4w_dbend(Nrs,dNr,dNs,Vn,g1,g2,h,Eb1,Eb2)
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: Nrs(4),dNr(4),dNs(4),Vn(4,3)
      REAL*8, INTENT(IN) :: g1(3),g2(3),h
      REAL*8, INTENT(OUT) :: Eb1(3,24),Eb2(3,24)
      REAL*8 :: xb1(3),xb2(3),S(3,3)
      REAL*8 :: gs1(3),gs2(3),xb1s(3),xb2s(3)
      INTEGER :: i,k,l
!
!     x_b derivatives: xb1 = d(x_b)/dr, xb2 = d(x_b)/ds
      do k=1,3
        xb1(k)=0.d0
        xb2(k)=0.d0
        do i=1,4
          xb1(k)=xb1(k)+0.5d0*h*dNr(i)*Vn(i,k)
          xb2(k)=xb2(k)+0.5d0*h*dNs(i)*Vn(i,k)
        enddo
      enddo
!
      do k=1,3
        do i=1,24
          Eb1(k,i)=0.d0
          Eb2(k,i)=0.d0
        enddo
      enddo
!
      do i=1,4
        call um4w_crossmat(Vn(i,1),Vn(i,2),Vn(i,3),S)
        do l=1,3
!         row-vector . matrix products
          gs1(l)=g1(1)*S(1,l)+g1(2)*S(2,l)+g1(3)*S(3,l)
          gs2(l)=g2(1)*S(1,l)+g2(2)*S(2,l)+g2(3)*S(3,l)
          xb1s(l)=xb1(1)*S(1,l)+xb1(2)*S(2,l)+xb1(3)*S(3,l)
          xb2s(l)=xb2(1)*S(1,l)+xb2(2)*S(2,l)+xb2(3)*S(3,l)
!         e^b1_11 = g1.u_b,r + xb1.u_m,r
          Eb1(1,6*(i-1)+3+l)=Eb1(1,6*(i-1)+3+l)
     &         +0.5d0*h*dNr(i)*gs1(l)
!         e^b1_12 = 0.5*(g1.u_b,s + g2.u_b,r + xb1.u_m,s + xb2.u_m,r)
          Eb1(2,6*(i-1)+3+l)=Eb1(2,6*(i-1)+3+l)
     &         +0.25d0*h*(dNs(i)*gs1(l)+dNr(i)*gs2(l))
!         e^b1_22 = g2.u_b,s + xb2.u_m,s
          Eb1(3,6*(i-1)+3+l)=Eb1(3,6*(i-1)+3+l)
     &         +0.5d0*h*dNs(i)*gs2(l)
!         e^b2_11 = xb1.u_b,r
          Eb2(1,6*(i-1)+3+l)=Eb2(1,6*(i-1)+3+l)
     &         +0.5d0*h*dNr(i)*xb1s(l)
!         e^b2_12 = 0.5*(xb1.u_b,s + xb2.u_b,r)
          Eb2(2,6*(i-1)+3+l)=Eb2(2,6*(i-1)+3+l)
     &         +0.25d0*h*(dNs(i)*xb1s(l)+dNr(i)*xb2s(l))
!         e^b2_22 = xb2.u_b,s
          Eb2(3,6*(i-1)+3+l)=Eb2(3,6*(i-1)+3+l)
     &         +0.5d0*h*dNs(i)*xb2s(l)
        enddo
!       translation columns of e^b1
        do k=1,3
!         e^b1_11
          Eb1(1,6*(i-1)+k)=Eb1(1,6*(i-1)+k)+dNr(i)*xb1(k)
!         e^b1_12
          Eb1(2,6*(i-1)+k)=Eb1(2,6*(i-1)+k)
     &         +0.5d0*(dNs(i)*xb1(k)+dNr(i)*xb2(k))
!         e^b1_22
          Eb1(3,6*(i-1)+k)=Eb1(3,6*(i-1)+k)+dNs(i)*xb2(k)
        enddo
      enddo
      RETURN
      END
!
!     covariant transverse shear B-matrices (rows e13, e23)
!     at a tying point (rp,sp), on all 24 dof
            !     covariant transverse shear B-matrices (rows e13, e23)
!     at a tying point (rp,sp), on all 24 dof
      SUBROUTINE um4w_shearp(X,Vn,h,rp,sp,B13,B23)
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: X(4,3),Vn(4,3),h,rp,sp
      REAL*8, INTENT(OUT) :: B13(24),B23(24)
      REAL*8 :: Nrs(4),dNr(4),dNs(4),g1(3),g2(3),g3(3)
      REAL*8 :: S(3,3),gs1(3),gs2(3)
      INTEGER :: i,k,l
      call um4w_shp(rp,sp,Nrs,dNr,dNs)
      do k=1,3
        g1(k)=0.d0
        g2(k)=0.d0
        g3(k)=0.d0
        do i=1,4
          g1(k)=g1(k)+dNr(i)*X(i,k)
          g2(k)=g2(k)+dNs(i)*X(i,k)
          g3(k)=g3(k)+0.5d0*h*Nrs(i)*Vn(i,k)
        enddo
      enddo
      do i=1,24
        B13(i)=0.d0
        B23(i)=0.d0
      enddo
      do i=1,4
        call um4w_crossmat(Vn(i,1),Vn(i,2),Vn(i,3),S)
        do l=1,3
          gs1(l)=g1(1)*S(1,l)+g1(2)*S(2,l)+g1(3)*S(3,l)
          gs2(l)=g2(1)*S(1,l)+g2(2)*S(2,l)+g2(3)*S(3,l)
        enddo
        do k=1,3
          B13(6*(i-1)+k)=0.5d0*dNr(i)*g3(k)
          B23(6*(i-1)+k)=0.5d0*dNs(i)*g3(k)
        enddo
        do l=1,3
          B13(6*(i-1)+3+l)=0.25d0*h*Nrs(i)*gs1(l)
          B23(6*(i-1)+3+l)=0.25d0*h*Nrs(i)*gs2(l)
        enddo
      enddo
      RETURN
      END
!
      SUBROUTINE um4w_shear(X,Vn,h,r,s,Bs)
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: X(4,3),Vn(4,3),h,r,s
      REAL*8, INTENT(OUT) :: Bs(2,24)
      REAL*8 :: B13A(24),B13B(24),B23C(24),B23D(24)
      REAL*8 :: B13(24),B23(24),Bscr(24)
      REAL*8 :: Nrs(4),dNr(4),dNs(4)
      REAL*8 :: g1(3),g2(3),gv3(3),c(3),e1l(3),e2l(3),e3l(3)
      REAL*8 :: Aq(3,3),Bq(3,3),Ainv(3,3),det,dd
      REAL*8 :: ga1,ga2,gb1,gb2,ga3,gb3,gc1,gc2,gc3
      REAL*8 :: c11,c12,c21,c22
      INTEGER :: n,kk,i
!
!     covariant bases at the evaluation point (r,s); the third
!     basis vector is the fiber direction x,t = (h/2)*sum(Ni*Vn_i)
      call um4w_shp(r,s,Nrs,dNr,dNs)
      do kk=1,3
        g1(kk)=0.d0
        g2(kk)=0.d0
        gv3(kk)=0.d0
        do i=1,4
          g1(kk)=g1(kk)+dNr(i)*X(i,kk)
          g2(kk)=g2(kk)+dNs(i)*X(i,kk)
          gv3(kk)=gv3(kk)+0.5d0*h*Nrs(i)*Vn(i,kk)
        enddo
      enddo
!
!     local orthonormal frame
      call um4_cross(g1,g2,c)
      det=dsqrt(c(1)*c(1)+c(2)*c(2)+c(3)*c(3))
      do kk=1,3
        e3l(kk)=c(kk)/det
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
!     duals of the fiber frame [g1,g2,gv3]
      do kk=1,3
        Aq(kk,1)=g1(kk)
        Aq(kk,2)=g2(kk)
        Aq(kk,3)=gv3(kk)
      enddo
      do kk=1,3
        do i=1,3
          Bq(kk,i)=Aq(i,kk)
        enddo
      enddo
      call um4_inv3(Bq,Ainv,det)
!
!     covariant shear rows at the tying points
      call um4w_shearp(X,Vn,h,0.d0,+1.d0,B13A,Bscr)
      call um4w_shearp(X,Vn,h,0.d0,-1.d0,B13B,Bscr)
      call um4w_shearp(X,Vn,h,+1.d0,0.d0,Bscr,B23C)
      call um4w_shearp(X,Vn,h,-1.d0,0.d0,Bscr,B23D)
!
!     assumed covariant components
      do n=1,24
        B13(n)=0.5d0*(1.d0+s)*B13A(n)+0.5d0*(1.d0-s)*B13B(n)
        B23(n)=0.5d0*(1.d0+r)*B23C(n)+0.5d0*(1.d0-r)*B23D(n)
      enddo
!
!     dual . local axis products
      ga1=Ainv(1,1)*e1l(1)+Ainv(2,1)*e1l(2)+Ainv(3,1)*e1l(3)
      ga2=Ainv(1,2)*e1l(1)+Ainv(2,2)*e1l(2)+Ainv(3,2)*e1l(3)
      gb1=Ainv(1,1)*e2l(1)+Ainv(2,1)*e2l(2)+Ainv(3,1)*e2l(3)
      gb2=Ainv(1,2)*e2l(1)+Ainv(2,2)*e2l(2)+Ainv(3,2)*e2l(3)
      ga3=Ainv(1,1)*e3l(1)+Ainv(2,1)*e3l(2)+Ainv(3,1)*e3l(3)
      gb3=Ainv(1,2)*e3l(1)+Ainv(2,2)*e3l(2)+Ainv(3,2)*e3l(3)
      gc1=Ainv(1,3)*e1l(1)+Ainv(2,3)*e1l(2)+Ainv(3,3)*e1l(3)
      gc2=Ainv(1,3)*e2l(1)+Ainv(2,3)*e2l(2)+Ainv(3,3)*e2l(3)
      gc3=Ainv(1,3)*e3l(1)+Ainv(2,3)*e3l(2)+Ainv(3,3)*e3l(3)
!
!     local cartesian shear components
      c11=2.d0*(ga1*gc3+gc1*ga3)
      c12=2.d0*(ga2*gc3+gc1*gb3)
      c21=2.d0*(gb1*gc3+gc2*ga3)
      c22=2.d0*(gb2*gc3+gc2*gb3)
      do n=1,24
        Bs(1,n)=c11*B13(n)+c12*B23(n)
        Bs(2,n)=c21*B13(n)+c22*B23(n)
      enddo
      RETURN
      END
!
      SUBROUTINE um4w_shell(X,h,Qin,Qs,mitcmem,K,nodes)
      USE um4w_mod
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: X(4,3),h,Qin(3,3),Qs(2,2)
      LOGICAL, INTENT(IN) :: mitcmem
      REAL*8, INTENT(OUT) :: K(24,24)
      INTEGER, INTENT(IN) :: nodes(4)
      REAL*8 :: gam(4),ET(3,12,4)
      REAL*8 :: Vn(4,3)
      REAL*8 :: g1(3),g2(3),c(3),nrm(3),e1l(3),e2l(3),e3l(3)
      REAL*8 :: Aq(3,3),Bq(3,3),Ainv(3,3),det
      REAL*8 :: Nrs(4),dNr(4),dNs(4)
      REAL*8 :: gp(2),gpt(2)
      REAL*8 :: B24(3,24),Bs(2,24),Bt(3,24)
      REAL*8 :: Emem(3,24),Eb1(3,24),Eb2(3,24)
      REAL*8 :: Eab12(3,12)
      REAL*8 :: Tm(3,3)
      REAL*8 :: ga1,ga2,gb1,gb2,dd,kdmax,tk
      REAL*8 :: q1,q2,q3,detJ2
      INTEGER :: i,j,kk,l,n,ii,jj,it
!
!     nodal directors: averaged normals shared between adjacent
!     elements (required for compatibility); fall back to the
!     element-local surface normals if the prepass did not run
      if(um4w_done.and.um4w_nk.ge.max(nodes(1),nodes(2),
     &     nodes(3),nodes(4))) then
        do i=1,4
          do kk=1,3
            Vn(i,kk)=xnav(kk,nodes(i))
          enddo
        enddo
      else
        do i=1,4
          if(i.eq.1) call um4w_shp(-1.d0,-1.d0,Nrs,dNr,dNs)
          if(i.eq.2) call um4w_shp(+1.d0,-1.d0,Nrs,dNr,dNs)
          if(i.eq.3) call um4w_shp(+1.d0,+1.d0,Nrs,dNr,dNs)
          if(i.eq.4) call um4w_shp(-1.d0,+1.d0,Nrs,dNr,dNs)
          do kk=1,3
            g1(kk)=0.d0
            g2(kk)=0.d0
            do j=1,4
              g1(kk)=g1(kk)+dNr(j)*X(j,kk)
              g2(kk)=g2(kk)+dNs(j)*X(j,kk)
            enddo
          enddo
          call um4_cross(g1,g2,c)
          dd=dsqrt(c(1)*c(1)+c(2)*c(2)+c(3)*c(3))
          do kk=1,3
            Vn(i,kk)=c(kk)/dd
          enddo
        enddo
      endif
!
!     MITC4+ membrane tying matrices (generic 3D machinery)
      call um4_center(X,gam)
      call um4_tri_et(X,gam,ET)
!
      gp(1)=-0.577350269189626d0
      gp(2)=+0.577350269189626d0
      gpt(1)=-0.577350269189626d0
      gpt(2)=+0.577350269189626d0
!
      K(:,:)=0.d0
!
      do ii=1,2
        do jj=1,2
!
!       mid-surface covariant bases at the Gauss point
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
!       duals of the frame [g1,g2,nrm]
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
!       covariant -> local cartesian products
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
!       membrane covariant coefficients on the translations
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
              Emem(kk,n)=0.d0
            enddo
          enddo
          do i=1,4
            do kk=1,3
              Emem(1,6*(i-1)+kk)=Eab12(1,3*(i-1)+kk)
              Emem(2,6*(i-1)+kk)=Eab12(2,3*(i-1)+kk)
              Emem(3,6*(i-1)+kk)=Eab12(3,3*(i-1)+kk)
            enddo
          enddo
!
!       bending coefficients
          call um4w_dbend(Nrs,dNr,dNs,Vn,g1,g2,h,Eb1,Eb2)
!
!       transverse shear (local cartesian, MITC4 tying)
          call um4w_shear(X,Vn,h,gp(ii),gp(jj),Bs)
!
!       through-thickness integration
          do it=1,2
            tk=gpt(it)
            do kk=1,3
              do n=1,24
                q1=Emem(1,n)+tk*Eb1(1,n)+tk*tk*Eb2(1,n)
                q2=Emem(2,n)+tk*Eb1(2,n)+tk*tk*Eb2(2,n)
                q3=Emem(3,n)+tk*Eb1(3,n)+tk*tk*Eb2(3,n)
                Bt(kk,n)=Tm(kk,1)*q1+Tm(kk,2)*q2+Tm(kk,3)*q3
              enddo
            enddo
!           K += Bt^T Qin Bt * (h/2) * detJ2
            do n=1,24
              do l=1,24
                dd=0.d0
                do kk=1,3
                  dd=dd+Bt(kk,n)*(Qin(kk,1)*Bt(1,l)+Qin(kk,2)*Bt(2,l)
     &                 +Qin(kk,3)*Bt(3,l))
                enddo
                K(n,l)=K(n,l)+dd*0.5d0*h*detJ2
              enddo
            enddo
          enddo
!         shear: K += Bs^T Qs Bs * h * detJ2
          do n=1,24
            do l=1,24
              dd=Bs(1,n)*(Qs(1,1)*Bs(1,l)+Qs(1,2)*Bs(2,l))
     &            +Bs(2,n)*(Qs(2,1)*Bs(1,l)+Qs(2,2)*Bs(2,l))
              K(n,l)=K(n,l)+dd*h*detJ2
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
      RETURN
      END
!
!     nodal directors: averaged normals shared between adjacent
!     elements (required for compatibility); fall back to the
!     element-local surface normals if the prepass did not run
      SUBROUTINE um4w_dirs(X,nodes,Vn)
      USE um4w_mod
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: X(4,3)
      INTEGER, INTENT(IN) :: nodes(4)
      REAL*8, INTENT(OUT) :: Vn(4,3)
      REAL*8 :: Nrs(4),dNr(4),dNs(4),g1(3),g2(3),c(3),dd
      INTEGER :: i,j,k
      if(um4w_done.and.um4w_nk.ge.max(nodes(1),nodes(2),
     &     nodes(3),nodes(4))) then
        do i=1,4
          do k=1,3
            Vn(i,k)=xnav(k,nodes(i))
          enddo
        enddo
      else
        do i=1,4
          if(i.eq.1) call um4w_shp(-1.d0,-1.d0,Nrs,dNr,dNs)
          if(i.eq.2) call um4w_shp(+1.d0,-1.d0,Nrs,dNr,dNs)
          if(i.eq.3) call um4w_shp(+1.d0,+1.d0,Nrs,dNr,dNs)
          if(i.eq.4) call um4w_shp(-1.d0,+1.d0,Nrs,dNr,dNs)
          do k=1,3
            g1(k)=0.d0
            g2(k)=0.d0
            do j=1,4
              g1(k)=g1(k)+dNr(j)*X(j,k)
              g2(k)=g2(k)+dNs(j)*X(j,k)
            enddo
          enddo
          call um4_cross(g1,g2,c)
          dd=dsqrt(c(1)*c(1)+c(2)*c(2)+c(3)*c(3))
          do k=1,3
            Vn(i,k)=c(k)/dd
          enddo
        enddo
      endif
      RETURN
      END
!
!     consistent covariant mass matrix
!     u(r,s,t) = sum(hi*ui) + (h/2)*t*sum(hi*(wi x Vn_i))
!     M = rho*int_A [ h*|u_m|^2 + (h^3/12)*|u_b|^2 ] dA
!     (the translation-rotation coupling integrates to zero over the
!     thickness because int_zeta zeta dzeta = 0); the rotational block
!     uses the nodal directors: u_b,i = -skew(Vn_i)*wi
      SUBROUTINE um4w_mass(X,h,rho,M,nodes)
      USE um4w_mod
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: X(4,3),h,rho
      REAL*8, INTENT(OUT) :: M(24,24)
      INTEGER, INTENT(IN) :: nodes(4)
      REAL*8 :: Nrs(4),dNr(4),dNs(4),g1(3),g2(3),c(3),detJ2
      REAL*8 :: Vn(4,3),S(3,3),S2(3,3)
      REAL*8 :: gp(2),dd,dm,dk
      INTEGER :: i,j,k,l,ii,jj,nq
!
!     nodal directors (averaged normals if available, local otherwise)
      if(um4w_done.and.um4w_nk.ge.max(nodes(1),nodes(2),
     &     nodes(3),nodes(4))) then
        do i=1,4
          do k=1,3
            Vn(i,k)=xnav(k,nodes(i))
          enddo
        enddo
      else
        do i=1,4
          if(i.eq.1) call um4w_shp(-1.d0,-1.d0,Nrs,dNr,dNs)
          if(i.eq.2) call um4w_shp(+1.d0,-1.d0,Nrs,dNr,dNs)
          if(i.eq.3) call um4w_shp(+1.d0,+1.d0,Nrs,dNr,dNs)
          if(i.eq.4) call um4w_shp(-1.d0,+1.d0,Nrs,dNr,dNs)
          do k=1,3
            g1(k)=0.d0
            g2(k)=0.d0
            do j=1,4
              g1(k)=g1(k)+dNr(j)*X(j,k)
              g2(k)=g2(k)+dNs(j)*X(j,k)
            enddo
          enddo
          call um4_cross(g1,g2,c)
          dd=dsqrt(c(1)*c(1)+c(2)*c(2)+c(3)*c(3))
          do k=1,3
            Vn(i,k)=c(k)/dd
          enddo
        enddo
      endif
!
      gp(1)=-0.577350269189626d0
      gp(2)=+0.577350269189626d0
      M(:,:)=0.d0
      do ii=1,2
        do jj=1,2
          call um4w_shp(gp(ii),gp(jj),Nrs,dNr,dNs)
          do k=1,3
            g1(k)=0.d0
            g2(k)=0.d0
            do i=1,4
              g1(k)=g1(k)+dNr(i)*X(i,k)
              g2(k)=g2(k)+dNs(i)*X(i,k)
            enddo
          enddo
          call um4_cross(g1,g2,c)
          detJ2=dsqrt(c(1)*c(1)+c(2)*c(2)+c(3)*c(3))
          dm=rho*h*detJ2
          dk=rho*h**3/12.d0*detJ2
          do i=1,4
            do j=1,4
              do k=1,3
                M(6*(i-1)+k,6*(j-1)+k)=
     &               M(6*(i-1)+k,6*(j-1)+k)+dm*Nrs(i)*Nrs(j)
              enddo
              call um4w_crossmat(Vn(i,1),Vn(i,2),Vn(i,3),S)
              call um4w_crossmat(Vn(j,1),Vn(j,2),Vn(j,3),S2)
              do k=1,3
                do l=1,3
                  dd=0.d0
                  do nq=1,3
                    dd=dd+S(nq,k)*S2(nq,l)
                  enddo
                  M(6*(i-1)+3+k,6*(j-1)+3+l)=
     &                 M(6*(i-1)+3+k,6*(j-1)+3+l)
     &                 +dk*Nrs(i)*Nrs(j)*dd
                enddo
              enddo
            enddo
          enddo
        enddo
      enddo
      RETURN
      END
!
! ================================================================
!     averaged nodal normals for the UM4/UM4C warped shell path
!
!     per-element nodal normals (from the bilinear surface
!     derivatives) are not compatible across adjacent elements;
!     the covariant shell kinematics requires one director per
!     NODE shared by all elements containing that node. This
!     module stores the area-weighted averaged nodal normal,
!     computed once by um4w_prepass before the assembly.
!
!
      subroutine um4w_prepass(nk,ne,ipkon,lakon,kon,co)
      use um4w_mod
      implicit none
      integer nk,ne,ipkon(*),kon(*)
      character*8 lakon(*)
      real*8 co(3,*)
      real*8, allocatable :: xnacc(:,:)
      real*8 g1(3),g2(3),c(3),dd,dNr(4),dNs(4),Nrs(4)
      integer i,j,k,l,node,indexe
!
      if(um4w_done) return
      um4w_done=.true.
      if(allocated(xnav)) deallocate(xnav)
      allocate(xnav(3,nk))
      allocate(xnacc(3,nk))
      xnav=0.d0
      xnacc=0.d0
      do i=1,ne
        if(ipkon(i).lt.0) cycle
        if(lakon(i)(1:3).ne.'UM4'.and.lakon(i)(1:3).ne.'UM5')
     &     cycle
        indexe=ipkon(i)
        do j=1,4
          node=kon(indexe+j)
          if(node.eq.0) cycle
          if(j.eq.1) call um4w_shp(-1.d0,-1.d0,Nrs,dNr,dNs)
          if(j.eq.2) call um4w_shp(+1.d0,-1.d0,Nrs,dNr,dNs)
          if(j.eq.3) call um4w_shp(+1.d0,+1.d0,Nrs,dNr,dNs)
          if(j.eq.4) call um4w_shp(-1.d0,+1.d0,Nrs,dNr,dNs)
          do k=1,3
            g1(k)=0.d0
            g2(k)=0.d0
          enddo
          do k=1,4
            do l=1,3
              g1(l)=g1(l)+dNr(k)*co(l,kon(indexe+k))
              g2(l)=g2(l)+dNs(k)*co(l,kon(indexe+k))
            enddo
          enddo
          call um4_cross(g1,g2,c)
          dd=dsqrt(c(1)*c(1)+c(2)*c(2)+c(3)*c(3))
          if(dd.lt.1.d-20) cycle
          do k=1,3
            xnacc(k,node)=xnacc(k,node)+c(k)
          enddo
        enddo
      enddo
      do node=1,nk
        dd=dsqrt(xnacc(1,node)**2+xnacc(2,node)**2
     &       +xnacc(3,node)**2)
        if(dd.gt.1.d-20) then
          do k=1,3
            xnav(k,node)=xnacc(k,node)/dd
          enddo
        else
          xnav(1,node)=0.d0
          xnav(2,node)=0.d0
          xnav(3,node)=1.d0
        endif
      enddo
      deallocate(xnacc)
      um4w_nk=nk
      return
      end
