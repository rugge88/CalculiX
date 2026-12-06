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
!     corotational utilities for flat 2D shell elements with six
!     degrees of freedom per node (3 translations + 3 rotations).
!     These routines are element independent: they can be applied
!     to any flat shell/plate element (US45, US3, ...) whose local
!     formulation is based on small strains (Belytschko-Schwer type
!     corotational formulation):
!
!        x_loc,ref = tm0 (x0 - c0)              (reference geometry)
!        u_loc,tra = tm (xd - cd) - x_loc,ref   (rigid motion filtered)
!        u_loc,rot = tm (theta_i - psi),  psi = axial(tm^T tm0)
!        K_tangent = P^T K_local P (+ geometric parts)
!        f_int     = P^T (K_local u_local + f_geo(u_local))
!
!     with tm/tm0 the current/reference element frame (rows = local
!     axes in global components), axial() the rotation vector of
!     the relative frame rotation and P = du_loc/du the corotational
!     projector. Rigid translations and rotations of the element
!     produce u_loc = 0, hence no spurious internal forces, while
!     the local stiffness matrix remains the small strain one.
!
!     In addition to the pure corotational (small local strain)
!     formulation, the local membrane strain is optionally upgraded
!     to a full Green-Lagrange strain: eps_GL = eps_lin + 1/2 q(u),
!     with q the quadratic form of the local translation gradients
!     (von Karman terms, including the in-plane gradient products).
!     The corresponding energy
!
!        U_geo = 1/2 int [eps_GL D eps_GL - eps_lin D eps_lin] dA
!
!     (D = thickness integrated membrane modulus) adds the initial
!     stress (geometric) stiffness: softening under compression,
!     hardening under tension, limit points and buckling. The local
!     gradient cora_fgeo is the exact derivative of U_geo, so the
!     corotational internal force remains conservative; the
!     consistent tangent is obtained by finite differences of
!     cora_fint and includes the geometric stiffness automatically.
!     cora_kg provides the analytic initial stress matrix built
!     from the membrane forces fm = (Nx, Ny, Nxy) of the prestressed
!     state, mapped through the corotational projector, for linear
!     buckling (*BUCKLE).
!
!     ---------------------------------------------------------------
!     cora_axes: element frame from nodal coordinates
!
      SUBROUTINE cora_axes(xd,nn,tm)
!
      IMPLICIT NONE
!
      INTEGER nn,i,j,k,m
      REAL*8 xd(4,3),tm(3,3)
      REAL*8 e1(3),e2(3),e3(3),dd,nv(3),c(3)
!
!     normal: sum of the cross products of consecutive edge vectors
!     (valid for any flat element with nn >= 3 nodes; degenerate
!     edges do not contribute)
!
      do k=1,3
         nv(k)=0.d0
      enddo
      do i=1,nn
         j=i+1
         if(j.gt.nn) j=1
         m=j+1
         if(m.gt.nn) m=1
         c(1)=(xd(j,2)-xd(i,2))*(xd(m,3)-xd(j,3))
     &        -(xd(j,3)-xd(i,3))*(xd(m,2)-xd(j,2))
         c(2)=(xd(j,3)-xd(i,3))*(xd(m,1)-xd(j,1))
     &        -(xd(j,1)-xd(i,1))*(xd(m,3)-xd(j,3))
         c(3)=(xd(j,1)-xd(i,1))*(xd(m,2)-xd(j,2))
     &        -(xd(j,2)-xd(i,2))*(xd(m,1)-xd(j,1))
         do k=1,3
            nv(k)=nv(k)+c(k)
         enddo
      enddo
      dd=dsqrt(nv(1)*nv(1)+nv(2)*nv(2)+nv(3)*nv(3))
      if(dd.lt.1.d-30) then
         write(*,*) '*ERROR in cora_axes: degenerate element'
         call exit(201)
      endif
      do k=1,3
         e3(k)=nv(k)/dd
      enddo
!
!     e1 along the first edge, orthogonalized against e3
!
      do k=1,3
         e1(k)=xd(2,k)-xd(1,k)
      enddo
      dd=e1(1)*e3(1)+e1(2)*e3(2)+e1(3)*e3(3)
      do k=1,3
         e1(k)=e1(k)-dd*e3(k)
      enddo
      dd=dsqrt(e1(1)*e1(1)+e1(2)*e1(2)+e1(3)*e1(3))
      if(dd.lt.1.d-30) then
         write(*,*) '*ERROR in cora_axes: degenerate element'
         call exit(201)
      endif
      do k=1,3
         e1(k)=e1(k)/dd
      enddo
!
!     e2 completes the right handed frame
!
      e2(1)=e3(2)*e1(3)-e1(2)*e3(3)
      e2(2)=e3(3)*e1(1)-e1(3)*e3(1)
      e2(3)=e3(1)*e1(2)-e1(1)*e3(2)
!
      do j=1,3
         tm(1,j)=e1(j)
         tm(2,j)=e2(j)
         tm(3,j)=e3(j)
      enddo
!
      RETURN
      END
!
!     ---------------------------------------------------------------
!     cora_tmg: block diagonal transformation from the frame
!
      SUBROUTINE cora_tmg(tm,nn,tmg)
!
      IMPLICIT NONE
!
      INTEGER nn,i,j,k
      REAL*8 tm(3,3),tmg(6*nn,6*nn)
!
      do i=1,6*nn
         do j=1,6*nn
            tmg(i,j)=0.d0
         enddo
      enddo
      do i=1,nn
         do j=1,3
            do k=1,3
               tmg(6*(i-1)+j,6*(i-1)+k)=tm(j,k)
               tmg(6*(i-1)+3+j,6*(i-1)+3+k)=tm(j,k)
            enddo
         enddo
      enddo
!
      RETURN
      END
!
!     ---------------------------------------------------------------
!     cora_psi: rotation vector of the relative frame rotation
!     (rotation carrying the reference frame onto the current
!     frame, in global components)
!
      SUBROUTINE cora_psi(tm,tm0,psi)
!
      IMPLICIT NONE
!
      INTEGER i,j
      REAL*8 tm(3,3),tm0(3,3),psi(3)
      REAL*8 r(3,3)
!
!     r = tm^T tm0 : rotation carrying the reference frame onto
!     the current frame (global components)
!
      do i=1,3
         do j=1,3
            r(i,j)=tm(1,i)*tm0(1,j)+tm(2,i)*tm0(2,j)
     &           +tm(3,i)*tm0(3,j)
         enddo
      enddo
      call cora_axial(r,psi)
!
      RETURN
      END
!
!     ---------------------------------------------------------------
!     cora_axial: rotation vector of a rotation matrix (quaternion
!     extraction, robust also for rotations close to 180 degrees)
!
      SUBROUTINE cora_axial(r,om)
!
      IMPLICIT NONE
!
      INTEGER i,j
      REAL*8 r(3,3),om(3)
      REAL*8 q4,sv(3),tr,phi,sn,dd
!
      tr=r(1,1)+r(2,2)+r(3,3)
      q4=0.5d0*dsqrt(dmax1(1.d0+tr,0.d0))
      sv(1)=0.25d0*(r(3,2)-r(2,3))
      sv(2)=0.25d0*(r(1,3)-r(3,1))
      sv(3)=0.25d0*(r(2,1)-r(1,2))
      if(q4.gt.1.d-4) then
         do i=1,3
            sv(i)=sv(i)/q4
         enddo
      else
!        rotation close to 180 degrees: extract from the diagonal
         i=1
         if(r(2,2).gt.r(i,i)) i=2
         if(r(3,3).gt.r(i,i)) i=3
         sv(i)=0.5d0*dsqrt(dmax1(r(i,i)+1.d0,0.d0))
         j=1+mod(i,3)
         sv(j)=(r(j,i)+r(i,j))*0.25d0/dmax1(sv(i),1.d-30)
         j=1+mod(j,3)
         sv(j)=(r(j,i)+r(i,j))*0.25d0/dmax1(sv(i),1.d-30)
      endif
!
      sn=dsqrt(sv(1)*sv(1)+sv(2)*sv(2)+sv(3)*sv(3))
      phi=2.d0*datan2(sn,q4)
      if(sn.lt.1.d-8.or.phi.lt.1.d-8) then
         do i=1,3
            om(i)=0.d0
         enddo
         return
      endif
!     sv = sin(phi/2) * unit axis  ->  om = phi * unit axis
      dd=phi/sn
      do i=1,3
         om(i)=dd*sv(i)
      enddo
!
      RETURN
      END
!
!     ---------------------------------------------------------------
!     cora_expn: exponential map of a rotation vector (Rodrigues
!     closed form, series fallback for small angles)
!
      SUBROUTINE cora_expn(v,r)
!
      IMPLICIT NONE
!
      REAL*8 v(3),r(3,3)
      REAL*8 ph,sa,cb
!
      ph=dsqrt(v(1)*v(1)+v(2)*v(2)+v(3)*v(3))
      if(ph.lt.1.d-12) then
         sa=1.d0-ph*ph/6.d0
         cb=0.5d0-ph*ph/24.d0
      else
         sa=dsin(ph)/ph
         cb=(1.d0-dcos(ph))/(ph*ph)
      endif
      r(1,1)=1.d0-cb*ph*ph+cb*v(1)*v(1)
      r(1,2)=-sa*v(3)+cb*v(1)*v(2)
      r(1,3)= sa*v(2)+cb*v(1)*v(3)
      r(2,1)= sa*v(3)+cb*v(2)*v(1)
      r(2,2)=1.d0-cb*ph*ph+cb*v(2)*v(2)
      r(2,3)=-sa*v(1)+cb*v(2)*v(3)
      r(3,1)=-sa*v(2)+cb*v(3)*v(1)
      r(3,2)= sa*v(1)+cb*v(3)*v(2)
      r(3,3)=1.d0-cb*ph*ph+cb*v(3)*v(3)
!
      RETURN
      END
!
!     ---------------------------------------------------------------
!     cora_om: exact relative rotation vector of a nodal rotation
!     th with respect to the frame rotation, in matrix form:
!
!        om = axial( exp(th^) qm^T ),   qm = tm^T tm0
!
!     This is the finite rotation composition of the corotational
!     local rotation (first order: om = th - psi). The nodal total
!     rotation is interpreted through the exponential map, so the
!     extraction is geometrically exact within the increment.
!     Working with the frame rotation MATRIX (and not with its
!     rotation vector psi) keeps the map continuous when the frame
!     rotation crosses 180 degrees: the physical composition is
!     unaffected, but a rotation VECTOR representation of psi jumps
!     by 2*pi there, which would make the residual derivatives
!     discontinuous.
!
      SUBROUTINE cora_om(th,qm,om)
!
      IMPLICIT NONE
!
      INTEGER i,j,k
      REAL*8 th(3),qm(3,3),om(3)
      REAL*8 rt(3,3),r(3,3)
!
      call cora_expn(th,rt)
      call cora_omr(rt,qm,om)
!
      RETURN
      END
!
!     ---------------------------------------------------------------
!     cora_omr: exact relative rotation vector of a nodal rotation
!     MATRIX r with respect to the frame rotation,
!
!        om = axial( r qm^T ),   qm = tm^T tm0
!
!     Updated-Lagrangian form: with r = exp(dv^) r0 (dv the nodal
!     rotation increment of the current iteration, r0 the stored
!     nodal rotation) the parameter Jacobians keep exactly the
!     total-rotation form with the substitution th -> dv, because
!     om = axial(exp(dv^) (r0 qm^T)) has the same structure as
!     axial(exp(th^) qm^T) with the constant matrix A = r0 qm^T.
!
      SUBROUTINE cora_omr(r,qm,om)
!
      IMPLICIT NONE
!
      INTEGER i,j,k
      REAL*8 r(3,3),qm(3,3),om(3)
      REAL*8 w(3,3)
!
      do i=1,3
         do j=1,3
            w(i,j)=0.d0
            do k=1,3
               w(i,j)=w(i,j)+r(i,k)*qm(j,k)
            enddo
         enddo
      enddo
      call cora_axial(w,om)
!
      RETURN
      END
!
!     ---------------------------------------------------------------
!     cora_mul3: 3x3 matrix product c = a b
!
      SUBROUTINE cora_mul3(a,b,c)
!
      IMPLICIT NONE
!
      INTEGER i,j,k
      REAL*8 a(3,3),b(3,3),c(3,3)
!
      do i=1,3
         do j=1,3
            c(i,j)=0.d0
            do k=1,3
               c(i,j)=c(i,j)+a(i,k)*b(k,j)
            enddo
         enddo
      enddo
!
      RETURN
      END
!
!     ---------------------------------------------------------------
!     cora_rupd: compose the rotation increment dv onto the stored
!     nodal rotation quaternion qn (qn <- exp(dv/2) x qn),
!     renormalized (the quaternion storage keeps the accumulated
!     rotation free of roundoff drift over many increments)
!
      SUBROUTINE cora_rupd(dv,qn)
!
      IMPLICIT NONE
!
      INTEGER i
      REAL*8 dv(3),qn(4)
      REAL*8 ph,sp,qd(4),q0
!
      ph=dsqrt(dv(1)*dv(1)+dv(2)*dv(2)+dv(3)*dv(3))
      if(ph.lt.1.d-12) then
         qd(1)=1.d0-ph*ph/8.d0
         sp=0.5d0
      else
         qd(1)=dcos(0.5d0*ph)
         sp=dsin(0.5d0*ph)/ph
      endif
      do i=1,3
         qd(i+1)=sp*dv(i)
      enddo
      q0=qd(1)*qn(1)-qd(2)*qn(2)-qd(3)*qn(3)-qd(4)*qn(4)
      dv(1)=qd(1)*qn(2)+qd(2)*qn(1)+qd(3)*qn(4)-qd(4)*qn(3)
      dv(2)=qd(1)*qn(3)-qd(2)*qn(4)+qd(3)*qn(1)+qd(4)*qn(2)
      dv(3)=qd(1)*qn(4)+qd(2)*qn(3)-qd(3)*qn(2)+qd(4)*qn(1)
      qn(1)=q0
      qn(2)=dv(1)
      qn(3)=dv(2)
      qn(4)=dv(3)
      ph=dsqrt(qn(1)*qn(1)+qn(2)*qn(2)+qn(3)*qn(3)+qn(4)*qn(4))
      do i=1,4
         qn(i)=qn(i)/ph
      enddo
!
      RETURN
      END
!
!     ---------------------------------------------------------------
!     cora_q2r: rotation matrix from a normalized quaternion
!
      SUBROUTINE cora_q2r(qn,r)
!
      IMPLICIT NONE
!
      REAL*8 qn(4),r(3,3)
!
      r(1,1)=qn(1)*qn(1)+qn(2)*qn(2)-qn(3)*qn(3)-qn(4)*qn(4)
      r(1,2)=2.d0*(qn(2)*qn(3)-qn(1)*qn(4))
      r(1,3)=2.d0*(qn(2)*qn(4)+qn(1)*qn(3))
      r(2,1)=2.d0*(qn(2)*qn(3)+qn(1)*qn(4))
      r(2,2)=qn(1)*qn(1)-qn(2)*qn(2)+qn(3)*qn(3)-qn(4)*qn(4)
      r(2,3)=2.d0*(qn(3)*qn(4)-qn(1)*qn(2))
      r(3,1)=2.d0*(qn(2)*qn(4)-qn(1)*qn(3))
      r(3,2)=2.d0*(qn(3)*qn(4)+qn(1)*qn(2))
      r(3,3)=qn(1)*qn(1)-qn(2)*qn(2)-qn(3)*qn(3)+qn(4)*qn(4)
!
      RETURN
      END
!
!     ---------------------------------------------------------------
!     cora_jacob: left (sl=+1) or right (sl=-1) Jacobian of SO(3)
!
!        J_l = I + ((1-cos phi)/phi^2) om^ + ((phi-sin phi)/phi^3) om^2
!        J_r = I - ((1-cos phi)/phi^2) om^ + ((phi-sin phi)/phi^3) om^2
!
      SUBROUTINE cora_jacob(om,sl,jm)
!
      IMPLICIT NONE
!
      INTEGER i,j
      REAL*8 om(3),jm(3,3),sl
      REAL*8 ph,c1,c2
!
      ph=dsqrt(om(1)*om(1)+om(2)*om(2)+om(3)*om(3))
      if(ph.lt.1.d-12) then
         c1=0.5d0-ph*ph/24.d0
         c2=1.d0/6.d0-ph*ph/120.d0
      else
         c1=(1.d0-dcos(ph))/(ph*ph)
         c2=(ph-dsin(ph))/(ph*ph*ph)
      endif
      do i=1,3
         do j=1,3
            jm(i,j)=c2*om(i)*om(j)
         enddo
         jm(i,i)=jm(i,i)+1.d0-c2*ph*ph
      enddo
      jm(1,2)=jm(1,2)-sl*c1*om(3)
      jm(1,3)=jm(1,3)+sl*c1*om(2)
      jm(2,1)=jm(2,1)+sl*c1*om(3)
      jm(2,3)=jm(2,3)-sl*c1*om(1)
      jm(3,1)=jm(3,1)-sl*c1*om(2)
      jm(3,2)=jm(3,2)+sl*c1*om(1)
!
      RETURN
      END
!
!     ---------------------------------------------------------------
!     cora_inv3: inverse of a 3x3 matrix (adjugate form)
!
      SUBROUTINE cora_inv3(a,b)
!
      IMPLICIT NONE
!
      REAL*8 a(3,3),b(3,3)
      REAL*8 det,idd
!
      det=a(1,1)*(a(2,2)*a(3,3)-a(2,3)*a(3,2))
     &     -a(1,2)*(a(2,1)*a(3,3)-a(2,3)*a(3,1))
     &     +a(1,3)*(a(2,1)*a(3,2)-a(2,2)*a(3,1))
      if(dabs(det).lt.1.d-30) then
         write(*,*) '*ERROR in cora_inv3: singular matrix'
         call exit(201)
      endif
      idd=1.d0/det
      b(1,1)=idd*(a(2,2)*a(3,3)-a(2,3)*a(3,2))
      b(1,2)=-idd*(a(1,2)*a(3,3)-a(1,3)*a(3,2))
      b(1,3)=idd*(a(1,2)*a(2,3)-a(1,3)*a(2,2))
      b(2,1)=-idd*(a(2,1)*a(3,3)-a(2,3)*a(3,1))
      b(2,2)=idd*(a(1,1)*a(3,3)-a(1,3)*a(3,1))
      b(2,3)=-idd*(a(1,1)*a(2,3)-a(1,3)*a(2,1))
      b(3,1)=idd*(a(2,1)*a(3,2)-a(2,2)*a(3,1))
      b(3,2)=-idd*(a(1,1)*a(3,2)-a(1,2)*a(3,1))
      b(3,3)=idd*(a(1,1)*a(2,2)-a(1,2)*a(2,1))
!
      RETURN
      END
!
!     ---------------------------------------------------------------
!     cora_setup: frame, transformation, reference geometry and
!     corotational local displacements
!
      SUBROUTINE cora_setup(xd,x0,vl,nn,r0,iul,tm,tmg,xloc,uloc,yloc)
!
      IMPLICIT NONE
!
      INTEGER nn,i,k,iul
      REAL*8 xd(4,3),x0(4,3),vl(6,4),r0(3,3,4)
      REAL*8 tm(3,3),tmg(6*nn,6*nn),xloc(4,3),uloc(6*nn),yloc(4,3)
      REAL*8 tm0(3,3),cd(3),c0(3),dg(3),ddv(3),th(3),om(3),qm(3,3)
      REAL*8 rt(3,3),rw(3,3)
!
!     reference and current element frame
!
      call cora_axes(x0,nn,tm0)
      call cora_axes(xd,nn,tm)
      call cora_tmg(tm,nn,tmg)
!
!     relative frame rotation as a MATRIX (rotation-vector
!     representations jump at 180 degrees, the matrix does not)
!
      do i=1,3
         do k=1,3
            qm(i,k)=tm(1,i)*tm0(1,k)+tm(2,i)*tm0(2,k)
     &           +tm(3,i)*tm0(3,k)
         enddo
      enddo
!
!     centroids of the deformed and the reference configuration
!
      do k=1,3
         cd(k)=0.d0
         c0(k)=0.d0
         do i=1,nn
            cd(k)=cd(k)+xd(i,k)
            c0(k)=c0(k)+x0(i,k)
         enddo
         cd(k)=cd(k)/dble(nn)
         c0(k)=c0(k)/dble(nn)
      enddo
!
      do i=1,nn
         do k=1,3
            dg(k)=x0(i,k)-c0(k)
            ddv(k)=xd(i,k)-cd(k)
            th(k)=vl(3+k,i)
         enddo
!
!     exact relative rotation of the node with respect to the
!     frame: om = axial(exp(th^) qm^T) (first order: th-psi).
!     Updated-Lagrangian mode (iul=1): th is the rotation
!     INCREMENT of the current iteration and r0(:,:,i) the stored
!     nodal rotation, om = axial(exp(th^) r0_i qm^T)
!
         if(iul.eq.1) then
            call cora_expn(th,rt)
            call cora_mul3(rt,r0(1,1,i),rw)
            call cora_omr(rw,qm,om)
         else
            call cora_om(th,qm,om)
         endif
!
!     reference geometry in the reference frame (constant)
!
         do k=1,3
            xloc(i,k)=tm0(k,1)*dg(1)+tm0(k,2)*dg(2)+tm0(k,3)*dg(3)
!
!     reference geometry in the current frame (needed by the
!     local Green-Lagrange strain of the geometric term)
!
            yloc(i,k)=tm(k,1)*dg(1)+tm(k,2)*dg(2)+tm(k,3)*dg(3)
!
!     local translations: deformed local position minus reference
!     local position (rigid translation and rotation filtered)
!
            uloc(6*(i-1)+k)=tm(k,1)*ddv(1)+tm(k,2)*ddv(2)
     &           +tm(k,3)*ddv(3)-xloc(i,k)
!
!     local rotations: relative rotation vector expressed in the
!     local frame
!
            uloc(6*(i-1)+3+k)=tm(k,1)*om(1)+tm(k,2)*om(2)
     &           +tm(k,3)*om(3)
         enddo
      enddo
!
      RETURN
      END
!
!     ---------------------------------------------------------------
!     cora_projuloc: corotational local displacements and their
!     derivatives with respect to the nodal degrees of freedom
!     (the corotational projector). The derivatives are evaluated
!     by central finite differences of the (cheap) kinematic map,
!     so the projector is consistent with the local displacement
!     extraction by construction (element independent corotational
!     approach, cf. Rankin/Brogan and Garcea et al.)
!
      SUBROUTINE cora_projuloc_fd(xd,x0,vl,nn,r0,iul,uloc,proj)
!
      IMPLICIT NONE
!
      INTEGER nn,i,j,k,idof,node,iul
      REAL*8 xd(4,3),x0(4,3),vl(6,4),r0(3,3,4)
      REAL*8 uloc(6*nn),proj(6*nn,6*nn)
      REAL*8 tm(3,3),tmg(6*nn,6*nn),xloc(4,3),ulp(6*nn),ulm(6*nn)
      REAL*8 yloc(4,3),yloctest(4,3)
      REAL*8 xdp(4,3),xdm(4,3),vlp(6,4),vlm(6,4)
      REAL*8 ht,hr,h,dd
!
      call cora_setup(xd,x0,vl,nn,r0,iul,tm,tmg,xloc,uloc,yloc)
!
!     perturbation sizes: element size for translations, small
!     angle for rotations
!
      ht=0.d0
      do i=1,nn
         j=i+1
         if(j.gt.nn) j=1
         dd=dsqrt((x0(j,1)-x0(i,1))**2+(x0(j,2)-x0(i,2))**2
     &        +(x0(j,3)-x0(i,3))**2)
         if(dd.gt.ht) ht=dd
      enddo
      ht=1.d-6*ht
      hr=1.d-6
!
      do idof=1,6*nn
         node=(idof-1)/6+1
         k=idof-6*(node-1)
         if(k.le.3) then
            h=ht
         else
            h=hr
         endif
!
         do i=1,nn
            do j=1,3
               xdp(i,j)=xd(i,j)
               xdm(i,j)=xd(i,j)
            enddo
            do j=1,6
               vlp(j,i)=vl(j,i)
               vlm(j,i)=vl(j,i)
            enddo
         enddo
!
         if(k.le.3) then
            xdp(node,k)=xdp(node,k)+h
            xdm(node,k)=xdm(node,k)-h
         else
            vlp(k,node)=vlp(k,node)+h
            vlm(k,node)=vlm(k,node)-h
         endif
!
         call cora_setup(xdp,x0,vlp,nn,r0,iul,tm,tmg,xloc,ulp,
     &        yloctest)
         call cora_setup(xdm,x0,vlm,nn,r0,iul,tm,tmg,xloc,ulm,
     &        yloctest)
!
         do i=1,6*nn
            proj(i,idof)=(ulp(i)-ulm(i))/(2.d0*h)
         enddo
      enddo
!
      RETURN
      END
!
!     ---------------------------------------------------------------
!     cora_projan: corotational local displacements and their
!     analytic derivatives with respect to the nodal degrees of
!     freedom (the corotational projector). Analytic counterpart
!     of cora_projuloc_fd: the frame Jacobians are obtained by
!     differentiating the frame construction of cora_axes, and
!     the sensitivity of the relative frame rotation vector psi
!     uses the inverse right Jacobian of SO(3) applied to the
!     spatial increment of the relative rotation. Consistent with
!     cora_setup by construction (same kinematic map), at a cost
!     of a few frame evaluations instead of 6*nn*2.
!
      SUBROUTINE cora_projan(xd,x0,vl,nn,r0,iul,uloc,proj)
!
      IMPLICIT NONE
!
      INTEGER nn,i,j,k,m,c,p,i1,i2,c2,iul
      REAL*8 xd(4,3),x0(4,3),vl(6,4),r0(3,3,4)
      REAL*8 uloc(6*nn),proj(6*nn,6*nn)
      REAL*8 tm(3,3),tm0(3,3),th(3),dg(3),ddv(3),cd(3),c0(3),qm(3,3)
      REAL*8 rt(3,3),rw(3,3)
      REAL*8 xloc(4,3),nv(3),d1(3),w1(3)
      REAL*8 a(3),b(3),sk(3,3),jv(3,3),jn(3,3),jd(3,3),jw(3,3)
      REAL*8 je1(3,3),je2(3,3),gv(3),cc(3)
      REAL*8 dt(3,3,3,4),omv(3,3,4),wc(3,3),om(3),vv(3)
      REAL*8 omi(3,4),jl(3,3),jr(3,3),ai(3,3,4),ni(3,3,4)
      REAL*8 dn,dw,dd,de1,dij
!
      call cora_axes(x0,nn,tm0)
      call cora_axes(xd,nn,tm)
      do i=1,3
         do k=1,3
            qm(i,k)=tm(1,i)*tm0(1,k)+tm(2,i)*tm0(2,k)
     &           +tm(3,i)*tm0(3,k)
         enddo
      enddo
!
      do k=1,3
         cd(k)=0.d0
         c0(k)=0.d0
         do i=1,nn
            cd(k)=cd(k)+xd(i,k)
            c0(k)=c0(k)+x0(i,k)
         enddo
         cd(k)=cd(k)/dble(nn)
         c0(k)=c0(k)/dble(nn)
      enddo
!
!     local displacements (identical to cora_setup)
!
      do i=1,nn
         do k=1,3
            dg(k)=x0(i,k)-c0(k)
            ddv(k)=xd(i,k)-cd(k)
            th(k)=vl(3+k,i)
         enddo
         if(iul.eq.1) then
            call cora_expn(th,rt)
            call cora_mul3(rt,r0(1,1,i),rw)
            call cora_omr(rw,qm,omi(1,i))
         else
            call cora_om(th,qm,omi(1,i))
         endif
         do k=1,3
            xloc(i,k)=tm0(k,1)*dg(1)+tm0(k,2)*dg(2)
     &           +tm0(k,3)*dg(3)
            uloc(6*(i-1)+k)=tm(k,1)*ddv(1)+tm(k,2)*ddv(2)
     &           +tm(k,3)*ddv(3)-xloc(i,k)
            uloc(6*(i-1)+3+k)=tm(k,1)*omi(1,i)+tm(k,2)*omi(2,i)
     &           +tm(k,3)*omi(3,i)
         enddo
      enddo
!
!     frame ingredients needed by the Jacobians: element normal
!     (unnormalized nv) and first edge direction d1
!
      do k=1,3
         nv(k)=0.d0
         d1(k)=xd(2,k)-xd(1,k)
      enddo
      do i=1,nn
         i1=i+1
         if(i1.gt.nn) i1=1
         i2=i1+1
         if(i2.gt.nn) i2=1
         cc(1)=(xd(i1,2)-xd(i,2))*(xd(i2,3)-xd(i1,3))
     &        -(xd(i1,3)-xd(i,3))*(xd(i2,2)-xd(i1,2))
         cc(2)=(xd(i1,3)-xd(i,3))*(xd(i2,1)-xd(i1,1))
     &        -(xd(i1,1)-xd(i,1))*(xd(i2,3)-xd(i1,3))
         cc(3)=(xd(i1,1)-xd(i,1))*(xd(i2,2)-xd(i1,2))
     &        -(xd(i1,2)-xd(i,2))*(xd(i2,1)-xd(i1,1))
         do k=1,3
            nv(k)=nv(k)+cc(k)
         enddo
      enddo
      dn=dsqrt(nv(1)*nv(1)+nv(2)*nv(2)+nv(3)*nv(3))
      de1=d1(1)*tm(3,1)+d1(2)*tm(3,2)+d1(3)*tm(3,3)
      do k=1,3
         w1(k)=d1(k)-de1*tm(3,k)
      enddo
      dw=dsqrt(w1(1)*w1(1)+w1(2)*w1(2)+w1(3)*w1(3))
!
!     frame Jacobians per node p and psi sensitivity
!
      do p=1,nn
!
!        J_v: derivative of the (unnormalized) normal direction
!        nv = sum_i a_i x b_i with a_i = x_{i+1}-x_i, b_i =
!        x_{i+2}-x_{i+1} (mod nn); d(a x b)/dx_p gives -skew(b)
!        for the a-part and +skew(a) for the b-part
!
         do k=1,3
            do c=1,3
               jv(k,c)=0.d0
            enddo
         enddo
         do i=1,nn
            i1=i+1
            if(i1.gt.nn) i1=1
            i2=i1+1
            if(i2.gt.nn) i2=1
            do k=1,3
               a(k)=xd(i1,k)-xd(i,k)
               b(k)=xd(i2,k)-xd(i1,k)
            enddo
            if(i1.eq.p) call cora_skadd(jv,b,-1.d0)
            if(i.eq.p)  call cora_skadd(jv,b, 1.d0)
            if(i2.eq.p) call cora_skadd(jv,a, 1.d0)
            if(i1.eq.p) call cora_skadd(jv,a,-1.d0)
         enddo
!
!        J_n = (I - e3 e3^T) J_v / |nv|
!
         do k=1,3
            do c=1,3
               dd=0.d0
               do m=1,3
                  dd=dd+tm(3,m)*jv(m,c)
               enddo
               jn(k,c)=(jv(k,c)-tm(3,k)*dd)/dn
            enddo
         enddo
!
!        J_d = (delta_{2,p} - delta_{1,p}) I ;
!        g = J_d e3 + J_n^T d ;
!        J_w = J_d - e3 g^T - (d.e3) J_n
!
         do k=1,3
            do c=1,3
               jd(k,c)=0.d0
            enddo
            jd(k,k)=0.d0
         enddo
         if(p.eq.2) then
            do k=1,3
               jd(k,k)=1.d0
            enddo
         endif
         if(p.eq.1) then
            do k=1,3
               jd(k,k)=-1.d0
            enddo
         endif
         do k=1,3
            gv(k)=0.d0
            do c=1,3
               gv(k)=gv(k)+jd(k,c)*tm(3,c)+jn(c,k)*d1(c)
            enddo
         enddo
         do k=1,3
            do c=1,3
               jw(k,c)=jd(k,c)-tm(3,k)*gv(c)-de1*jn(k,c)
            enddo
         enddo
!
!        J_e1 = (I - e1 e1^T) J_w / |w|
!
         do k=1,3
            do c=1,3
               dd=0.d0
               do m=1,3
                  dd=dd+tm(1,m)*jw(m,c)
               enddo
               je1(k,c)=(jw(k,c)-tm(1,k)*dd)/dw
            enddo
         enddo
!
!        J_e2 = skew(e3) J_e1 - skew(e1) J_n
!
         do c=1,3
            je2(1,c)=tm(3,2)*je1(3,c)-tm(3,3)*je1(2,c)
     &           -tm(1,2)*jn(3,c)+tm(1,3)*jn(2,c)
            je2(2,c)=tm(3,3)*je1(1,c)-tm(3,1)*je1(3,c)
     &           -tm(1,3)*jn(1,c)+tm(1,1)*jn(3,c)
            je2(3,c)=tm(3,1)*je1(2,c)-tm(3,2)*je1(1,c)
     &           -tm(1,1)*jn(2,c)+tm(1,2)*jn(1,c)
         enddo
!
!        store the frame Jacobians dt(k,m,c,p) = dtm(k,m)/dx_p(c)
!
         do c=1,3
            do m=1,3
               dt(1,m,c,p)=je1(m,c)
               dt(2,m,c,p)=je2(m,c)
               dt(3,m,c,p)=jn(m,c)
            enddo
         enddo
!
!        frame rotation sensitivity: for each coordinate direction
!        c the spatial increment of the relative frame rotation is
!        vee(Dt_c^T tm) (matrix form, branch free); the rotation
!        blocks below apply -J_r(om)^-1 to it
!
         do c=1,3
            do i=1,3
               do j=1,3
                  dd=0.d0
                  do k=1,3
                     dd=dd+dt(k,i,c,p)*tm(k,j)
                  enddo
                  wc(i,j)=dd
               enddo
            enddo
            omv(1,c,p)=0.5d0*(wc(3,2)-wc(2,3))
            omv(2,c,p)=0.5d0*(wc(1,3)-wc(3,1))
            omv(3,c,p)=0.5d0*(wc(2,1)-wc(1,2))
         enddo
      enddo
!
!     exact rotation blocks per node i:
!        d om / d theta_i = J_l(om)^-1 J_l(theta)
!        d om / d x       = -J_r(om)^-1 vee(Dt_c^T tm)
!     (parameter Jacobians)
!
      do i=1,nn
         do k=1,3
            th(k)=vl(3+k,i)
         enddo
         call cora_jacob(omi(1,i),1.d0,jl)
         call cora_inv3(jl,jr)
         call cora_jacob(th,1.d0,jl)
         do k=1,3
            do m=1,3
               dd=0.d0
               do c=1,3
                  dd=dd+jr(k,c)*jl(c,m)
               enddo
               ni(k,m,i)=dd
            enddo
         enddo
         call cora_jacob(omi(1,i),-1.d0,jr)
         call cora_inv3(jr,ai(1,1,i))
      enddo
!
!     assemble the projector blocks
!
      do i=1,6*nn
         do j=1,6*nn
            proj(i,j)=0.d0
         enddo
      enddo
      do i=1,nn
         do j=1,nn
            dij=0.d0
            if(i.eq.j) dij=1.d0
            do k=1,3
               do c=1,3
                  dd=tm(k,c)*(dij-1.d0/dble(nn))
                  do m=1,3
                     dd=dd+dt(k,m,c,j)*(xd(i,m)-cd(m))
                  enddo
                  proj(6*(i-1)+k,6*(j-1)+c)=dd
                  proj(6*(i-1)+k,6*(j-1)+3+c)=0.d0
                  dd=0.d0
                  do m=1,3
                     vv(m)=0.d0
                     do c2=1,3
                        vv(m)=vv(m)-ai(m,c2,i)*omv(c2,c,j)
                     enddo
                  enddo
                  do m=1,3
                     dd=dd+dt(k,m,c,j)*omi(m,i)+tm(k,m)*vv(m)
                  enddo
                  proj(6*(i-1)+3+k,6*(j-1)+c)=dd
                  dd=0.d0
                  do m=1,3
                     dd=dd+tm(k,m)*ni(m,c,i)
                  enddo
                  proj(6*(i-1)+3+k,6*(j-1)+3+c)=dd*dij
               enddo
            enddo
         enddo
      enddo
!
      RETURN
      END
!
!     ---------------------------------------------------------------
!     cora_skadd: add s * skew(v) to the 3x3 matrix jm
!
      SUBROUTINE cora_skadd(jm,v,s)
!
      IMPLICIT NONE
!
      INTEGER k
      REAL*8 jm(3,3),v(3),s
!
      jm(1,2)=jm(1,2)-s*v(3)
      jm(1,3)=jm(1,3)+s*v(2)
      jm(2,1)=jm(2,1)+s*v(3)
      jm(2,3)=jm(2,3)-s*v(1)
      jm(3,1)=jm(3,1)-s*v(2)
      jm(3,2)=jm(3,2)+s*v(1)
!
      RETURN
      END
!
!     ---------------------------------------------------------------
!     cora_sol3: solve the 3x3 linear system jm x = rhs
!
      SUBROUTINE cora_sol3(jm,rhs,x)
!
      IMPLICIT NONE
!
      INTEGER k
      REAL*8 jm(3,3),rhs(3),x(3),det,idd
!
      det=jm(1,1)*(jm(2,2)*jm(3,3)-jm(2,3)*jm(3,2))
     &     -jm(1,2)*(jm(2,1)*jm(3,3)-jm(2,3)*jm(3,1))
     &     +jm(1,3)*(jm(2,1)*jm(3,2)-jm(2,2)*jm(3,1))
      if(dabs(det).lt.1.d-30) then
         write(*,*) '*ERROR in cora_sol3: singular system'
         call exit(201)
      endif
      idd=1.d0/det
      x(1)=idd*((jm(2,2)*jm(3,3)-jm(2,3)*jm(3,2))*rhs(1)
     &     -(jm(1,2)*jm(3,3)-jm(1,3)*jm(3,2))*rhs(2)
     &     +(jm(1,2)*jm(2,3)-jm(1,3)*jm(2,2))*rhs(3))
      x(2)=idd*(-(jm(2,1)*jm(3,3)-jm(2,3)*jm(3,1))*rhs(1)
     &     +(jm(1,1)*jm(3,3)-jm(1,3)*jm(3,1))*rhs(2)
     &     -(jm(1,1)*jm(2,3)-jm(1,3)*jm(2,1))*rhs(3))
      x(3)=idd*((jm(2,1)*jm(3,2)-jm(2,2)*jm(3,1))*rhs(1)
     &     -(jm(1,1)*jm(3,2)-jm(1,2)*jm(3,1))*rhs(2)
     &     +(jm(1,1)*jm(2,2)-jm(1,2)*jm(2,1))*rhs(3))
!
      RETURN
      END
!
!     ---------------------------------------------------------------
!     cora_fgeo: gradient of the local Green-Lagrange membrane
!     correction energy with respect to the local degrees of
!     freedom. The local membrane strain is eps_lin + 1/2 q, with
!     q the quadratic form of the translation gradients; only the
!     translation degrees of freedom contribute. dm is the
!     thickness integrated plane stress modulus (t*D), yloc the
!     element geometry in the current local frame, uloc the
!     corotational local displacements (per node u,v,w,rx,ry,rz).
!
      SUBROUTINE cora_fgeo(yloc,uloc,nn,dm,fgeo)
!
      IMPLICIT NONE
!
      INTEGER nn,i,j,k,ig,kg2
      REAL*8 yloc(4,3),uloc(6*nn),dm(3,3),fgeo(6*nn)
      REAL*8 gp(2),r,s,detJm,detinvJm
      REAL*8 Nrs(4),dNr(4),dNs(4),Jm(2,2),invJm(2,2)
      REAL*8 dNx(4),dNy(4),bm(3,24),g(6),q(3),ee(3),fn(3)
      REAL*8 amat(6,3),w6(6),dd
!
      do i=1,6*nn
         fgeo(i)=0.d0
      enddo
!
      gp(1)=-0.577350269189626d0
      gp(2)=+0.577350269189626d0
!
      do i=1,2
         do j=1,2
            r=gp(i)
            s=gp(j)
            call us4_Ni(r,s,yloc,Nrs,dNr,dNs,Jm,invJm,detJm,
     &           detinvJm,dNx,dNy)
            call us4_Bmi(dNx,dNy,bm)
!
!     linear membrane strain and translation gradients
!
            do k=1,3
               ee(k)=0.d0
               do ig=1,6*nn
                  ee(k)=ee(k)+bm(k,ig)*uloc(ig)
               enddo
            enddo
            do k=1,6
               g(k)=0.d0
            enddo
            do k=1,nn
               g(1)=g(1)+dNx(k)*uloc(6*(k-1)+1)
               g(2)=g(2)+dNy(k)*uloc(6*(k-1)+1)
               g(3)=g(3)+dNx(k)*uloc(6*(k-1)+2)
               g(4)=g(4)+dNy(k)*uloc(6*(k-1)+2)
               g(5)=g(5)+dNx(k)*uloc(6*(k-1)+3)
               g(6)=g(6)+dNy(k)*uloc(6*(k-1)+3)
            enddo
!
!     quadratic correction q = 1/2 * d(g^T g)/d(gradient) components
!
            q(1)=g(1)*g(1)+g(3)*g(3)+g(5)*g(5)
            q(2)=g(2)*g(2)+g(4)*g(4)+g(6)*g(6)
            q(3)=g(1)*g(2)+g(3)*g(4)+g(5)*g(6)
!
!     membrane forces of the Green-Lagrange strain:
!     fn = dm (eps_lin + 1/2 q)
!
            do k=1,3
               fn(k)=0.d0
               do ig=1,3
                  fn(k)=fn(k)+dm(k,ig)*(ee(ig)+0.5d0*q(ig))
               enddo
            enddo
!
!     derivative of q with respect to the translation gradients:
!     columns amat(:,j) = d q_j / d g; then the second term of the
!     energy gradient is 1/2 gt^T (amat fn)
!
            do k=1,6
               do ig=1,3
                  amat(k,ig)=0.d0
               enddo
            enddo
            amat(1,1)=2.d0*g(1)
            amat(3,1)=2.d0*g(3)
            amat(5,1)=2.d0*g(5)
            amat(2,2)=2.d0*g(2)
            amat(4,2)=2.d0*g(4)
            amat(6,2)=2.d0*g(6)
            amat(1,3)=g(2)
            amat(2,3)=g(1)
            amat(3,3)=g(4)
            amat(4,3)=g(3)
            amat(5,3)=g(6)
            amat(6,3)=g(5)
            do k=1,6
               w6(k)=0.d0
               do ig=1,3
                  w6(k)=w6(k)+0.5d0*amat(k,ig)*fn(ig)
               enddo
            enddo
!
!     fgeo = d U_geo / d u_loc = int [ B^T dm (1/2 q)
!                                    + gt^T (1/2 amat fn) ] dA
!
            do k=1,3
               dd=0.d0
               do ig=1,3
                  dd=dd+dm(k,ig)*0.5d0*q(ig)
               enddo
               do ig=1,6*nn
                  fgeo(ig)=fgeo(ig)+bm(k,ig)*dd*detJm
               enddo
            enddo
            do k=1,6
               dd=w6(k)
               do ig=1,nn
                  kg2=6*(ig-1)+(k+1)/2
                  if(mod(k,2).eq.1) then
                     fgeo(kg2)=fgeo(kg2)+dd*dNx(ig)*detJm
                  else
                     fgeo(kg2)=fgeo(kg2)+dd*dNy(ig)*detJm
                  endif
               enddo
            enddo
         enddo
      enddo
!
      RETURN
      END
!
!     ---------------------------------------------------------------
!     cora_fint: corotational internal force vector
!     f_int = P^T (K_local u_local + f_geo(u_local)), with P the
!     corotational projector; this is the derivative of the local
!     strain energy (small strain part + Green-Lagrange membrane
!     correction) with respect to the global degrees of freedom
!     (conservative formulation, self equilibrated for rigid body
!     motions)
!
      SUBROUTINE cora_fint(xd,x0,vl,nn,r0,iul,kloc,dm,fint)
!
      IMPLICIT NONE
!
      INTEGER nn,iul
      REAL*8 xd(4,3),x0(4,3),vl(6,4),r0(3,3,4)
      REAL*8 kloc(6*nn,6*nn),fint(6*nn),dm(3,3)
      REAL*8 uloc(6*nn),proj(6*nn,6*nn),floc(6*nn),fgeo(6*nn)
      REAL*8 tm(3,3),tmg(6*nn,6*nn),xloc(4,3),yloc(4,3)
!
      call cora_projan(xd,x0,vl,nn,r0,iul,uloc,proj)
      call cora_setup(xd,x0,vl,nn,r0,iul,tm,tmg,xloc,uloc,yloc)
      floc=matmul(kloc,uloc)
!
!     the Green-Lagrange membrane correction is taken on the
!     REFERENCE local geometry xloc (constant, frame
!     independent). On yloc (the reference geometry seen in the
!     current frame, which depends on u) the correction would be
!     the gradient of U_geo only with respect to uloc, missing
!     the chain term (dyloc/du)^T dU_geo/dyloc: the residual
!     would not be a gradient (non conservative, asymmetric
!     Jacobian, inconsistent tangent and loss of quadratic
!     Newton convergence). With xloc, U_geo = U_geo(uloc) and
!     fint is the exact gradient of the element energy.
!
      call cora_fgeo(xloc,uloc,nn,dm,fgeo)
      fint=matmul(transpose(proj),floc+fgeo)
!
      RETURN
      END
!
!     ---------------------------------------------------------------
!     cora_tangent: consistent tangent of the corotational internal
!     force by element level central finite differences. The local
!     stiffness matrix is constant, so the only nonlinear parts are
!     the corotational projector and the local displacement vector,
!     which are cheap to evaluate; the resulting tangent is a
!     consistent linearization of the residual used by the Newton
!     iteration (quadratic convergence), also for large rotations.
!
      SUBROUTINE cora_tangent(xd,x0,vl,nn,r0,iul,kloc,dm,stiff,lds)
!
      IMPLICIT NONE
!
      INTEGER nn,lds,i,j,k,idof,node,iul
      REAL*8 xd(4,3),x0(4,3),vl(6,4),r0(3,3,4)
      REAL*8 kloc(6*nn,6*nn),stiff(lds,6*nn),dm(3,3)
      REAL*8 xdp(4,3),xdm(4,3),vlp(6,4),vlm(6,4)
      REAL*8 fp(6*nn),fm(6*nn),ht,hr,h,dd
!
      ht=0.d0
      do i=1,nn
         j=i+1
         if(j.gt.nn) j=1
         dd=dsqrt((x0(j,1)-x0(i,1))**2+(x0(j,2)-x0(i,2))**2
     &        +(x0(j,3)-x0(i,3))**2)
         if(dd.gt.ht) ht=dd
      enddo
      ht=1.d-6*ht
      hr=1.d-6
!
      do idof=1,6*nn
         node=(idof-1)/6+1
         k=idof-6*(node-1)
         if(k.le.3) then
            h=ht
         else
            h=hr
         endif
!
         do i=1,nn
            do j=1,3
               xdp(i,j)=xd(i,j)
               xdm(i,j)=xd(i,j)
            enddo
            do j=1,6
               vlp(j,i)=vl(j,i)
               vlm(j,i)=vl(j,i)
            enddo
         enddo
!
         if(k.le.3) then
            xdp(node,k)=xdp(node,k)+h
            xdm(node,k)=xdm(node,k)-h
         else
            vlp(k,node)=vlp(k,node)+h
            vlm(k,node)=vlm(k,node)-h
         endif
!
         call cora_fint(xdp,x0,vlp,nn,r0,iul,kloc,dm,fp)
         call cora_fint(xdm,x0,vlm,nn,r0,iul,kloc,dm,fm)
!
         do i=1,6*nn
            stiff(i,idof)=(fp(i)-fm(i))/(2.d0*h)
         enddo
      enddo
!
!     remove finite difference noise asymmetry
!
      do i=1,6*nn
         do j=i+1,6*nn
            dd=0.5d0*(stiff(i,j)+stiff(j,i))
            stiff(i,j)=dd
            stiff(j,i)=dd
         enddo
      enddo
!
      RETURN
      END
!
!     ---------------------------------------------------------------
!     cora_kg: initial stress (geometric) stiffness matrix of the
!     corotational element for linear buckling:
!
!        K_g = int G^T S(N) G dA
!
!     with G the translation gradient matrix and S(N) the stress
!     matrix built from the membrane forces fm = (Nx,Ny,Nxy) of
!     the prestressed state (element mean, thickness integrated).
!     The returned matrix is the classical stress
!     stiffness (positive under tension); the caller must negate it
!     for the CalculiX buckling matrix convention.
!
      SUBROUTINE cora_kg(xd,x0,vl,nn,fm,xloc,stiff,lds)
!
      IMPLICIT NONE
!
      INTEGER nn,lds,i,j,k,ig,i9
      REAL*8 xd(4,3),x0(4,3),vl(6,4)
      REAL*8 fm(3),stiff(lds,6*nn),xloc(4,3)
      REAL*8 tm(3,3),tmg(6*nn,6*nn),yloc(4,3)
      REAL*8 gp(2),r,s,detJm,detinvJm
      REAL*8 Nrs(4),dNr(4),dNs(4),Jm(2,2),invJm(2,2)
      REAL*8 dNx(4),dNy(4),gt(6,6*nn),sg(6,6)
      REAL*8 kgl(6*nn,6*nn),dd
!
      gp(1)=-0.577350269189626d0
      gp(2)=+0.577350269189626d0
!
      do i=1,6*nn
         do j=1,6*nn
            kgl(i,j)=0.d0
         enddo
      enddo
!
      do i=1,2
         do j=1,2
            r=gp(i)
            s=gp(j)
            call us4_Ni(r,s,xloc,Nrs,dNr,dNs,Jm,invJm,detJm,
     &           detinvJm,dNx,dNy)
!
!     gradient matrix of the local translations:
!     rows: u,x u,y v,x v,y w,x w,y
!
            do k=1,6
               do ig=1,6*nn
                  gt(k,ig)=0.d0
               enddo
            enddo
            do ig=1,nn
               gt(1,6*(ig-1)+1)=dNx(ig)
               gt(2,6*(ig-1)+1)=dNy(ig)
               gt(3,6*(ig-1)+2)=dNx(ig)
               gt(4,6*(ig-1)+2)=dNy(ig)
               gt(5,6*(ig-1)+3)=dNx(ig)
               gt(6,6*(ig-1)+3)=dNy(ig)
            enddo
!
!     stress matrix: 2x2 blocks fm for each displacement component
!
            do k=1,6
               do ig=1,6
                  sg(k,ig)=0.d0
               enddo
            enddo
            sg(1,1)=fm(1)
            sg(1,2)=fm(3)
            sg(2,1)=fm(3)
            sg(2,2)=fm(2)
            sg(3,3)=fm(1)
            sg(3,4)=fm(3)
            sg(4,3)=fm(3)
            sg(4,4)=fm(2)
            sg(5,5)=fm(1)
            sg(5,6)=fm(3)
            sg(6,5)=fm(3)
            sg(6,6)=fm(2)
!
!     local geometric matrix: gt^T sg gt
!
            do k=1,6*nn
               do ig=1,6*nn
                  dd=0.d0
                  do i9=1,6
                     dd=dd+gt(i9,k)*
     &                    (sg(i9,1)*gt(1,ig)+sg(i9,2)*gt(2,ig)
     &                    +sg(i9,3)*gt(3,ig)+sg(i9,4)*gt(4,ig)
     &                    +sg(i9,5)*gt(5,ig)+sg(i9,6)*gt(6,ig))
                  enddo
                  kgl(k,ig)=kgl(k,ig)+dd*detJm
               enddo
            enddo
         enddo
      enddo
!
!     the local geometric matrix is returned; the caller maps it
!     to the global degrees of freedom with the same linear
!     transformation used for the local stiffness matrix (the
!     corotational projector is NOT used: linear buckling is a
!     linearization about the small strain reference state, and
!     the left hand stiffness matrix of the eigenproblem is the
!     linear one)
!
      do i=1,6*nn
         do j=1,6*nn
            stiff(i,j)=kgl(i,j)
         enddo
      enddo
!
      RETURN
      
      END
