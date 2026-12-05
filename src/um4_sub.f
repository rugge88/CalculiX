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
!     kernel routines for the UM4 shell element (MITC4+ formulation)
!
!     based on:
!     Y. Ko, P.-S. Lee, K.-J. Bathe, "The MITC4+ shell element and its
!     performance", Computers and Structures 169 (2016) 57-68
!
!     the element uses the same flat-frame kinematics as the US45
!     element (5 dof per node + artificial drilling stiffness), with
!     - transverse shear: MITC4 tying (Dvorkin & Bathe 1984)
!     - membrane strains: MITC4+ assumed strain field obtained from
!       four triangular subdomains of the element mid-surface
!
      SUBROUTINE um4_cross(a,b,c)
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: a(3),b(3)
      REAL*8, INTENT(OUT) :: c(3)
      c(1)=a(2)*b(3)-a(3)*b(2)
      c(2)=a(3)*b(1)-a(1)*b(3)
      c(3)=a(1)*b(2)-a(2)*b(1)
      RETURN
      END
!
!     inverse of a 3x3 matrix (cofactor expansion)
      SUBROUTINE um4_inv3(A,B,det)
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: A(3,3)
      REAL*8, INTENT(OUT) :: B(3,3)
      REAL*8, INTENT(OUT) :: det
      det=A(1,1)*(A(2,2)*A(3,3)-A(2,3)*A(3,2))
     &   -A(1,2)*(A(2,1)*A(3,3)-A(2,3)*A(3,1))
     &   +A(1,3)*(A(2,1)*A(3,2)-A(2,2)*A(3,1))
      B(1,1)= (A(2,2)*A(3,3)-A(2,3)*A(3,2))/det
      B(1,2)=-(A(1,2)*A(3,3)-A(1,3)*A(3,2))/det
      B(1,3)= (A(1,2)*A(2,3)-A(1,3)*A(2,2))/det
      B(2,1)=-(A(2,1)*A(3,3)-A(2,3)*A(3,1))/det
      B(2,2)= (A(1,1)*A(3,3)-A(1,3)*A(3,1))/det
      B(2,3)=-(A(1,1)*A(2,3)-A(1,3)*A(2,1))/det
      B(3,1)= (A(2,1)*A(3,2)-A(2,2)*A(3,1))/det
      B(3,2)=-(A(1,1)*A(3,2)-A(1,2)*A(3,1))/det
      B(3,3)= (A(1,1)*A(2,2)-A(1,2)*A(2,1))/det
      RETURN
      END
!
!     center point coefficients gamma (Eqs. (8)-(9), Appendix A of
!     Ko, Lee & Bathe 2016); the center point is the mean of the two
!     weighted geometric centroids of the two triangle pairs
      SUBROUTINE um4_center(X,gam)
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: X(4,3)
      REAL*8, INTENT(OUT) :: gam(4)
      REAL*8 :: c(3),x21(3),x31(3),x41(3),x32(3),x42(3)
      REAL*8 :: A1,A2,A3,A4,dd
      INTEGER :: i
      do i=1,3
        x21(i)=X(2,i)-X(1,i)
        x31(i)=X(3,i)-X(1,i)
        x41(i)=X(4,i)-X(1,i)
        x32(i)=X(3,i)-X(2,i)
        x42(i)=X(4,i)-X(2,i)
      enddo
!     A1: triangle (1,2,4); A2: triangle (2,3,4)
      call um4_cross(x21,x41,c)
      A1=0.5d0*dsqrt(c(1)*c(1)+c(2)*c(2)+c(3)*c(3))
      call um4_cross(x32,x42,c)
      A2=0.5d0*dsqrt(c(1)*c(1)+c(2)*c(2)+c(3)*c(3))
!     A3: triangle (1,2,3); A4: triangle (1,3,4)
      call um4_cross(x21,x31,c)
      A3=0.5d0*dsqrt(c(1)*c(1)+c(2)*c(2)+c(3)*c(3))
      call um4_cross(x31,x41,c)
      A4=0.5d0*dsqrt(c(1)*c(1)+c(2)*c(2)+c(3)*c(3))
      dd=A1+A2
      gam(1)=(1.d0+A1/dd)/6.d0
      gam(3)=(1.d0+A2/dd)/6.d0
      dd=A3+A4
      gam(2)=(1.d0+A3/dd)/6.d0
      gam(4)=(1.d0+A4/dd)/6.d0
      RETURN
      END
!
!     transported covariant membrane strain coefficient matrices of
!     the four triangular domains (Eqs. (10)-(15) of Ko, Lee & Bathe)
!
!     ET(3,12,4): 3 covariant strain components (11,12,22),
!     12 translational dof (u,v,w of nodes 1..4),
!     4 triangles:
!     t=1: bottom (1,2,5), tying point (0,-1)
!     t=2: top    (3,4,5), tying point (0,+1)
!     t=3: left   (4,1,5), tying point (-1,0)
!     t=4: right  (2,3,5), tying point (+1,0)
      SUBROUTINE um4_tri_et(X,gam,ET)
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: X(4,3),gam(4)
      REAL*8, INTENT(OUT) :: ET(3,12,4)
      REAL*8 :: X5(3),g1t(3),g2t(3),g1q(3),g2q(3),nrm(3),c(3)
      REAL*8 :: At(3,3),Bt(3,3),Ainv(3,3),det
      REAL*8 :: Cm(2,2),Etr(3,12)
      REAL*8 :: dNr(4),dNs(4),dd,sg
      INTEGER :: t,i,k,l,n,nt,p,q
      REAL*8 :: tying(2,4)
      INTEGER :: tri(2,4)
      data tri /1,2,3,4,2,3,4,1/
      data tying /0.d0,0.d0,0.d0,0.d0,-1.d0,1.d0,-1.d0,1.d0/
!
!     node pairs: tri(1,t),tri(2,t) are the two corner nodes;
!     tying position: (tying(1,t),tying(2,t)) = (r,s)
!     t=1: (1,2) at (0,-1); t=2: (3,4) at (0,+1)
!     t=3: (4,1) at (-1,0); t=4: (2,3) at (+1,0)
      tying(1,1)=0.d0
      tying(2,1)=-1.d0
      tying(1,2)=0.d0
      tying(2,2)=1.d0
      tying(1,3)=-1.d0
      tying(2,3)=0.d0
      tying(1,4)=1.d0
      tying(2,4)=0.d0
!
      X5(:)=0.d0
      do i=1,4
        do k=1,3
          X5(k)=X5(k)+gam(i)*X(i,k)
        enddo
      enddo
!
      do t=1,4
        p=tri(1,t)
        q=tri(2,t)
!
!       covariant base vectors of the triangular domain
        do k=1,3
          g1t(k)=X(p,k)-X5(k)
          g2t(k)=X(q,k)-X5(k)
        enddo
!
!       covariant base vectors of the quad at the tying point
        dd=0.d0
        sg=0.d0
        dNr(1)=-0.25d0*(1.d0-sg)
        dNr(2)=+0.25d0*(1.d0-sg)
        dNr(3)=+0.25d0*(1.d0+sg)
        dNr(4)=-0.25d0*(1.d0+sg)
        dNs(1)=-0.25d0*(1.d0-dd)
        dNs(2)=-0.25d0*(1.d0+dd)
        dNs(3)=+0.25d0*(1.d0+dd)
        dNs(4)=+0.25d0*(1.d0-dd)
        do k=1,3
          g1q(k)=0.d0
          g2q(k)=0.d0
          do i=1,4
            g1q(k)=g1q(k)+dNr(i)*X(i,k)
            g2q(k)=g2q(k)+dNs(i)*X(i,k)
          enddo
        enddo
        call um4_cross(g1q,g2q,c)
        dd=dsqrt(c(1)*c(1)+c(2)*c(2)+c(3)*c(3))
        do k=1,3
          nrm(k)=c(k)/dd
        enddo
!
!       dual vectors of the triangular frame [g1t,g2t,nrm]:
!       columns of the inverse of the transposed base matrix
        do k=1,3
          At(k,1)=g1t(k)
          At(k,2)=g2t(k)
          At(k,3)=nrm(k)
        enddo
        do k=1,3
          do l=1,3
            Bt(k,l)=At(l,k)
          enddo
        enddo
        call um4_inv3(Bt,Ainv,det)
!
!       transport matrix C(i,k) = gq_i . dual^k
        do i=1,2
          do k=1,2
            Cm(i,k)=0.d0
            do l=1,3
              if(i.eq.1) then
                Cm(i,k)=Cm(i,k)+g1q(l)*Ainv(l,k)
              else
                Cm(i,k)=Cm(i,k)+g2q(l)*Ainv(l,k)
              endif
            enddo
          enddo
        enddo
!
!       covariant membrane strains of the triangular domain as a
!       linear function of the 12 translational dof
!       row 1: e11 = g1t.u,1 ; row 2: e22 = g2t.u,2
!       row 3: e12 = 0.5*(g1t.u,2 + g2t.u,1)
!       u,1 = u_p - u_5 ; u,2 = u_q - u_5 ; u_5 = sum(gam*u)
        do n=1,12
          do k=1,3
            Etr(k,n)=0.d0
          enddo
        enddo
        do nt=1,4
          do k=1,3
            Etr(1,3*(nt-1)+k)=Etr(1,3*(nt-1)+k)+(g1t(k)*gam(nt))*(-1.d0)
            Etr(2,3*(nt-1)+k)=Etr(2,3*(nt-1)+k)+(g2t(k)*gam(nt))*(-1.d0)
            Etr(3,3*(nt-1)+k)=Etr(3,3*(nt-1)+k)
     &           +(-0.5d0)*((g1t(k)+g2t(k))*gam(nt))
          enddo
        enddo
        do k=1,3
          Etr(1,3*(p-1)+k)=Etr(1,3*(p-1)+k)+g1t(k)
          Etr(2,3*(q-1)+k)=Etr(2,3*(q-1)+k)+g2t(k)
          Etr(3,3*(q-1)+k)=Etr(3,3*(q-1)+k)+0.5d0*g1t(k)
          Etr(3,3*(p-1)+k)=Etr(3,3*(p-1)+k)+0.5d0*g2t(k)
        enddo
!
!       transport to the natural coordinate system of the quad
!       (Eq. (15)): e_ij = e_kl*(g_i.g~^k)*(g_j.g~^l)
        do n=1,12
          ET(1,n,t)=Cm(1,1)*Cm(1,1)*Etr(1,n)
     &            +2.d0*Cm(1,1)*Cm(1,2)*Etr(3,n)
     &            +Cm(1,2)*Cm(1,2)*Etr(2,n)
          ET(2,n,t)=Cm(1,1)*Cm(2,1)*Etr(1,n)
     &            +(Cm(1,1)*Cm(2,2)+Cm(1,2)*Cm(2,1))*Etr(3,n)
     &            +Cm(1,2)*Cm(2,2)*Etr(2,n)
          ET(3,n,t)=Cm(2,1)*Cm(2,1)*Etr(1,n)
     &            +2.d0*Cm(2,1)*Cm(2,2)*Etr(3,n)
     &            +Cm(2,2)*Cm(2,2)*Etr(2,n)
        enddo
      enddo
      RETURN
      END
!
!     assumed membrane strain-displacement matrix (Eqs. (16)-(19))
!     evaluated at the point (r,s); the covariant components are
!     converted to local cartesian membrane strains
      SUBROUTINE um4_Bm(X,ET,r,s,bm)
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: X(4,3),ET(3,12,4),r,s
      REAL*8, INTENT(OUT) :: bm(3,24)
      REAL*8 :: EAB(3,12),Eloc(3,12)
      REAL*8 :: dNr(4),dNs(4),g1(3),g2(3),c(3),nrm(3)
      REAL*8 :: Aq(3,3),Bq(3,3),Ainv(3,3),det
      REAL*8 :: a1,a2,b1,b2,T(3,3)
      REAL*8 :: Nrs(4),dNx(4),dNy(4),Jm(2,2),invJm(2,2)
      REAL*8 :: detJm,detinvJm
      INTEGER :: i,j,k,n
!
!     assumed covariant membrane strain coefficients
!     (Eq. (18)-(19) with d=0):
!     e~ = 1/4*(eA+eB+eC+eD)
!          + 1/2*(eC-eD)*r + 1/2*(eA-eB)*s
!     with eA=top, eB=bottom, eC=right, eD=left (see um4_tri_et)
      do k=1,3
        do n=1,12
          EAB(k,n)=0.25d0*(ET(k,n,1)+ET(k,n,2)+ET(k,n,3)+ET(k,n,4))
     &            +0.5d0*(ET(k,n,4)-ET(k,n,3))*r
     &            +0.5d0*(ET(k,n,2)-ET(k,n,1))*s
        enddo
      enddo
!
!     covariant base vectors of the quad at (r,s)
      dNr(1)=-0.25d0*(1.d0-s)
      dNr(2)=+0.25d0*(1.d0-s)
      dNr(3)=+0.25d0*(1.d0+s)
      dNr(4)=-0.25d0*(1.d0+s)
      dNs(1)=-0.25d0*(1.d0-r)
      dNs(2)=-0.25d0*(1.d0+r)
      dNs(3)=+0.25d0*(1.d0+r)
      dNs(4)=+0.25d0*(1.d0-r)
      do k=1,3
        g1(k)=0.d0
        g2(k)=0.d0
        do i=1,4
          g1(k)=g1(k)+dNr(i)*X(i,k)
          g2(k)=g2(k)+dNs(i)*X(i,k)
        enddo
      enddo
      call um4_cross(g1,g2,c)
      det=dsqrt(c(1)*c(1)+c(2)*c(2)+c(3)*c(3))
      do k=1,3
        nrm(k)=c(k)/det
      enddo
!
!     dual vectors of the quad frame at (r,s)
      do k=1,3
        Aq(k,1)=g1(k)
        Aq(k,2)=g2(k)
        Aq(k,3)=nrm(k)
      enddo
      do k=1,3
        do i=1,3
          Bq(k,i)=Aq(i,k)
        enddo
      enddo
      call um4_inv3(Bq,Ainv,det)
      a1=Ainv(1,1)
      a2=Ainv(1,2)
      b1=Ainv(2,1)
      b2=Ainv(2,2)
!
!     conversion of covariant components to local cartesian
!     membrane strains (x = e1, y = e2 of the element frame)
      T(1,1)=a1*a1
      T(1,2)=2.d0*a1*a2
      T(1,3)=a2*a2
      T(2,1)=b1*b1
      T(2,2)=2.d0*b1*b2
      T(2,3)=b2*b2
      T(3,1)=2.d0*a1*b1
      T(3,2)=2.d0*(a1*b2+a2*b1)
      T(3,3)=2.d0*a2*b2
      do k=1,3
        do n=1,12
          Eloc(k,n)=T(k,1)*EAB(1,n)+T(k,2)*EAB(2,n)
     &            +T(k,3)*EAB(3,n)
        enddo
      enddo
!
!     assemble the membrane strain-displacement matrix (3,24)
      do k=1,3
        do n=1,24
          bm(k,n)=0.d0
        enddo
      enddo
      do i=1,4
        do k=1,3
          bm(1,6*(i-1)+k)=Eloc(1,3*(i-1)+k)
          bm(2,6*(i-1)+k)=Eloc(2,3*(i-1)+k)
          bm(3,6*(i-1)+k)=Eloc(3,3*(i-1)+k)
        enddo
      enddo
      RETURN
      END
!
!     membrane stiffness matrix (2x2 Gauss integration)
      SUBROUTINE um4_Km(X,Dm,Ki)
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: X(4,3),Dm(3,3)
      REAL*8, INTENT(OUT) :: Ki(24,24)
      REAL*8 :: Nrs(4),dNr(4),dNs(4),Jm(2,2),invJm(2,2)
      REAL*8 :: detJm,detinvJm,dNx(4),dNy(4)
      REAL*8 :: g_p(4,2),ri,si,gam(4),ET(3,12,4),bm(3,24)
      INTEGER :: k
      data g_p /-0.577350269189626d0,-0.577350269189626d0,
     &          0.577350269189626d0, 0.577350269189626d0,
     &         -0.577350269189626d0,-0.577350269189626d0,
     &          0.577350269189626d0, 0.577350269189626d0/
!
!     g_p(k,1)=r, g_p(k,2)=s of the four Gauss points
      g_p(1,1)=-0.577350269189626d0
      g_p(2,1)=+0.577350269189626d0
      g_p(3,1)=+0.577350269189626d0
      g_p(4,1)=-0.577350269189626d0
      g_p(1,2)=-0.577350269189626d0
      g_p(2,2)=-0.577350269189626d0
      g_p(3,2)=+0.577350269189626d0
      g_p(4,2)=+0.577350269189626d0
!
      call um4_center(X,gam)
      call um4_tri_et(X,gam,ET)
      Ki(:,:)=0.d0
      do k=1,4
        ri=g_p(k,1)
        si=g_p(k,2)
        call us4_Ni(ri,si,X,Nrs,dNr,dNs,Jm,invJm,detJm,detinvJm,
     &       dNx,dNy)
        call um4_Bm(X,ET,ri,si,bm)
        Ki=Ki+matmul(matmul(transpose(bm),Dm),bm)*detJm
      enddo
      RETURN
      END
!
!     assumed transverse shear strain-displacement matrix
!     (MITC4 tying, Eq. (5) of the paper):
!     e_rt = 0.5*(1+s)*e_rt(A at (0,+1)) + 0.5*(1-s)*e_rt(B at (0,-1))
!     e_st = 0.5*(1+r)*e_st(C at (+1,0)) + 0.5*(1-r)*e_st(D at (-1,0))
!     in the local element frame: row 1 = gamma_xz = w,x + theta_y
!                               row 2 = gamma_yz = w,y - theta_x
      SUBROUTINE um4_Bs_ANS(r,s,x,bs_ANS)
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: r,s,x(4,3)
      REAL*8, INTENT(OUT) :: bs_ANS(2,24)
      REAL*8 :: Nrs(4),dNr(4),dNs(4),Jm(2,2),invJm(2,2)
      REAL*8 :: detJm,detinvJm,dNx(4),dNy(4)
      REAL*8 :: NxA(4),NxB(4),NyC(4),NyD(4),NA(4),NB(4),NC(4),ND(4)
      INTEGER :: i,k
!
!     tying point A = (0,+1): row 1 sampling
      call us4_Ni(0.d0,+1.d0,x,Nrs,dNr,dNs,Jm,invJm,detJm,
     &     detinvJm,dNx,dNy)
      do i=1,4
        NxA(i)=dNx(i)
        NA(i)=Nrs(i)
      enddo
!     tying point B = (0,-1): row 1 sampling
      call us4_Ni(0.d0,-1.d0,x,Nrs,dNr,dNs,Jm,invJm,detJm,
     &     detinvJm,dNx,dNy)
      do i=1,4
        NxB(i)=dNx(i)
        NB(i)=Nrs(i)
      enddo
!     tying point C = (+1,0): row 2 sampling
      call us4_Ni(+1.d0,0.d0,x,Nrs,dNr,dNs,Jm,invJm,detJm,
     &     detinvJm,dNx,dNy)
      do i=1,4
        NyC(i)=dNy(i)
        NC(i)=Nrs(i)
      enddo
!     tying point D = (-1,0): row 2 sampling
      call us4_Ni(-1.d0,0.d0,x,Nrs,dNr,dNs,Jm,invJm,detJm,
     &     detinvJm,dNx,dNy)
      do i=1,4
        NyD(i)=dNy(i)
        ND(i)=Nrs(i)
      enddo
!
      do i=1,2
        do k=1,24
          bs_ANS(i,k)=0.d0
        enddo
      enddo
      do i=1,4
!       row 1: gamma_xz = w,x + theta_y
        bs_ANS(1,6*(i-1)+3)=0.5d0*(1.d0+s)*NxA(i)
     &                     +0.5d0*(1.d0-s)*NxB(i)
        bs_ANS(1,6*(i-1)+5)=0.5d0*(1.d0+s)*NA(i)
     &                     +0.5d0*(1.d0-s)*NB(i)
!       row 2: gamma_yz = w,y - theta_x
        bs_ANS(2,6*(i-1)+3)=0.5d0*(1.d0+r)*NyC(i)
     &                     +0.5d0*(1.d0-r)*NyD(i)
        bs_ANS(2,6*(i-1)+4)=-(0.5d0*(1.d0+r)*NC(i)
     &                     +0.5d0*(1.d0-r)*ND(i))
      enddo
      RETURN
      END
!
!     transverse shear stiffness matrix (2x2 Gauss integration)
      SUBROUTINE um4_Ks(X,Ds,Ki)
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: X(4,3),Ds(2,2)
      REAL*8, INTENT(OUT) :: Ki(24,24)
      REAL*8 :: Nrs(4),dNr(4),dNs(4),Jm(2,2),invJm(2,2)
      REAL*8 :: detJm,detinvJm,dNx(4),dNy(4)
      REAL*8 :: g_p(4,2),ri,si,bs(2,24)
      INTEGER :: k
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
      Ki(:,:)=0.d0
      do k=1,4
        ri=g_p(k,1)
        si=g_p(k,2)
        call us4_Ni(ri,si,X,Nrs,dNr,dNs,Jm,invJm,detJm,detinvJm,
     &       dNx,dNy)
        call um4_Bs_ANS(ri,si,X,bs)
        Ki=Ki+matmul(matmul(transpose(bs),Ds),bs)*detJm
      enddo
      RETURN
      END
