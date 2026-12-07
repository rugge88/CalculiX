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
!     cora_fgeoN: Green-Lagrange membrane geometric force given the
!     membrane stress resultants directly (elastoplastic case). The
!     local material fint already contains the B^T N term evaluated
!     with the full Green-Lagrange membrane strain (ee + 1/2 q), so
!     here only the gradient term int gt^T (1/2 amat N) dA remains.
!     fngp(k,kp) is the membrane force resultant per unit reference
!     area at Gauss point kp (same 2x2 ordering as um4pl: kp=1 (-,-),
!     2 (+,-), 3 (+,+), 4 (-,+)).
!
      SUBROUTINE cora_fgeoN(xloc,uloc,nn,fngp,fgeo)
!
      IMPLICIT NONE
!
      INTEGER nn,i,k,kp,ig,kg2
      REAL*8 xloc(4,3),uloc(6*nn),fngp(3,4),fgeo(6*nn)
      REAL*8 r,s,detJm,detinvJm
      REAL*8 Nrs(4),dNr(4),dNs(4),Jm(2,2),invJm(2,2)
      REAL*8 dNx(4),dNy(4),g(6),q(3),fn(3)
      REAL*8 amat(6,3),w6(6),dd,g_p(4,2)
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
      do i=1,6*nn
         fgeo(i)=0.d0
      enddo
!
      do kp=1,4
         r=g_p(kp,1)
         s=g_p(kp,2)
         call us4_Ni(r,s,xloc,Nrs,dNr,dNs,Jm,invJm,detJm,
     &        detinvJm,dNx,dNy)
!
!     translation gradients
!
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
!     membrane force resultants at this Gauss point (given)
!
         do k=1,3
            fn(k)=fngp(k,kp)
         enddo
!
!     derivative of q with respect to the translation gradients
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
!     fgeo = int gt^T (1/2 amat N) dA
!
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
!
      RETURN
      END
!
!     ---------------------------------------------------------------
!     cora_fintp: corotational internal force with a user supplied
!     LOCAL fint (e.g. the layered elastoplastic fint, which is not
!     K*u): fint = P^T (floc + fgeoN), with P the corotational
!     projector and fgeoN built from the membrane stress resultants
!     fngp(3,4). The local fint must already include the B^T N term
!     with the full Green-Lagrange membrane strain.
!
      SUBROUTINE cora_fintp(xd,x0,vl,nn,r0,iul,floc,fngp,fint)
!
      IMPLICIT NONE
!
      INTEGER nn,iul
      REAL*8 xd(4,3),x0(4,3),vl(6,4),r0(3,3,4)
      REAL*8 floc(6*nn),fngp(3,4),fint(6*nn)
      REAL*8 uloc(6*nn),proj(6*nn,6*nn),fgeo(6*nn)
      REAL*8 tm(3,3),tmg(6*nn,6*nn),xloc(4,3),yloc(4,3)
!
      call cora_projan(xd,x0,vl,nn,r0,iul,uloc,proj)
      call cora_setup(xd,x0,vl,nn,r0,iul,tm,tmg,xloc,uloc,yloc)
      call cora_fgeoN(xloc,uloc,nn,fngp,fgeo)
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
!
!     ---------------------------------------------------------------
!     cora_djac: directional derivative of the SO(3) Jacobian of
!     cora_jacob: dj = dJ_sl(x).v (sl=+1 left, sl=-1 right).
!     Validated symbolically against sympy (see
!     doc/us45_cora_tangent_derivation); series branches keep full
!     precision at small rotation angles.
!
      SUBROUTINE cora_djac(x,v,sl,dj)
!
      IMPLICIT NONE
!
      INTEGER i,j
      REAL*8 x(3),v(3),dj(3,3),sl
      REAL*8 ph,ph2,xv,c1,c2,c1p,c2p,dphi,dc1,dc2
!
      ph=dsqrt(x(1)*x(1)+x(2)*x(2)+x(3)*x(3))
      xv=x(1)*v(1)+x(2)*v(2)+x(3)*v(3)
      if(ph.lt.1.d-12) then
         do i=1,3
            do j=1,3
               dj(i,j)=0.d0
            enddo
         enddo
         dj(1,2)=-sl*0.5d0*v(3)
         dj(1,3)= sl*0.5d0*v(2)
         dj(2,1)= sl*0.5d0*v(3)
         dj(2,3)=-sl*0.5d0*v(1)
         dj(3,1)=-sl*0.5d0*v(2)
         dj(3,2)= sl*0.5d0*v(1)
         RETURN
      endif
      if(ph.lt.1.d-2) then
         ph2=ph*ph
         c1 =0.5d0-ph2/24.d0+ph2*ph2/720.d0
         c2 =1.d0/6.d0-ph2/120.d0+ph2*ph2/5040.d0
         c1p=-ph/12.d0+ph*ph2/180.d0
         c2p=-ph/60.d0+ph*ph2/1260.d0
      else
         c1 =(1.d0-dcos(ph))/(ph*ph)
         c2 =(ph-dsin(ph))/(ph*ph*ph)
         c1p= dsin(ph)/(ph*ph)
     &        -2.d0*(1.d0-dcos(ph))/(ph*ph*ph)
         c2p=(1.d0-dcos(ph))/(ph*ph*ph)
     &        -3.d0*(ph-dsin(ph))/(ph*ph*ph*ph)
      endif
      dphi=xv/ph
      dc1=c1p*dphi
      dc2=c2p*dphi
      do i=1,3
         do j=1,3
            dj(i,j)=dc2*x(i)*x(j)+c2*(v(i)*x(j)+x(i)*v(j))
         enddo
         dj(i,i)=dj(i,i)-(dc2*ph*ph+2.d0*c2*xv)
      enddo
      dj(1,2)=dj(1,2)-sl*(dc1*x(3)+c1*v(3))
      dj(1,3)=dj(1,3)+sl*(dc1*x(2)+c1*v(2))
      dj(2,1)=dj(2,1)+sl*(dc1*x(3)+c1*v(3))
      dj(2,3)=dj(2,3)-sl*(dc1*x(1)+c1*v(1))
      dj(3,1)=dj(3,1)-sl*(dc1*x(2)+c1*v(2))
      dj(3,2)=dj(3,2)+sl*(dc1*x(1)+c1*v(1))
!
      RETURN
      END
!
!     ---------------------------------------------------------------
!     cora_triadd: element frame tm = [e1;e2;e3] (identical to
!     cora_axes) with its FIRST derivatives
!        dt(k,m,c,p) = dtm(k,m)/dxd(p,c)
!     (identical to the frame Jacobians of cora_projan) and its
!     SECOND derivatives
!        d2t(k,m,c,p,e,l) = d2tm(k,m)/dxd(p,c)dxd(l,e)
!     needed by the analytic consistent tangent. The second
!     derivatives follow from the chain rule on the triad
!     construction (normalization Hessian and cross products);
!     every block is verified symbolically, see
!     doc/us45_cora_tangent_derivation.
!
      SUBROUTINE cora_triadd(xd,nn,tm,dt,d2t)
!
      IMPLICIT NONE
!
      INTEGER nn,i,j,k,m,c,p,l,e,i1,i2
      REAL*8 xd(4,3),tm(3,3)
      REAL*8 dt(3,3,3,4),d2t(3,3,3,4,3,4)
      REAL*8 nv(3),d1(3),w1(3),e1(3),e2(3),e3(3)
      REAL*8 dn,dw,dde1,dd,dgp(3)
      REAL*8 a(3),b(3),cc(3)
      REAL*8 jv4(3,3,4),jn4(3,3,4),jw4(3,3,4)
      REAL*8 jd(3,3),gv(3),je1(3,3),je2(3,3),jv(3,3)
      REAL*8 ddnv(3,3,3),j2n(3,3,3),j2w1(3,3,3)
      REAL*8 j2e1(3,3,3),j2e2(3,3,3)
      REAL*8 exv(3,3,3)
      REAL*8 s1,s2,s3,s4,va,vb,vc,d1e3a,d1e3b
      REAL*8 cbp,cap,db1,da1,coef,dda,ddb
!
!     triad (identical to cora_axes)
!
      do k=1,3
         nv(k)=0.d0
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
      if(dn.lt.1.d-30) then
         write(*,*) '*ERROR in cora_triadd: degenerate element'
         call exit(201)
      endif
      do k=1,3
         e3(k)=nv(k)/dn
      enddo
      do k=1,3
         d1(k)=xd(2,k)-xd(1,k)
      enddo
      dde1=d1(1)*e3(1)+d1(2)*e3(2)+d1(3)*e3(3)
      do k=1,3
         w1(k)=d1(k)-dde1*e3(k)
      enddo
      dw=dsqrt(w1(1)*w1(1)+w1(2)*w1(2)+w1(3)*w1(3))
      if(dw.lt.1.d-30) then
         write(*,*) '*ERROR in cora_triadd: degenerate element'
         call exit(201)
      endif
      do k=1,3
         e1(k)=w1(k)/dw
      enddo
      e2(1)=e3(2)*e1(3)-e1(2)*e3(3)
      e2(2)=e3(3)*e1(1)-e1(3)*e3(1)
      e2(3)=e3(1)*e1(2)-e1(1)*e3(2)
      do j=1,3
         tm(1,j)=e1(j)
         tm(2,j)=e2(j)
         tm(3,j)=e3(j)
      enddo
!
!     first derivatives per node p (identical to cora_projan)
!
      do p=1,nn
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
         do k=1,3
            do c=1,3
               dd=0.d0
               do m=1,3
                  dd=dd+tm(3,m)*jv(m,c)
               enddo
               jn4(k,c,p)=(jv(k,c)-tm(3,k)*dd)/dn
            enddo
         enddo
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
               gv(k)=gv(k)+jd(k,c)*tm(3,c)+jn4(c,k,p)*d1(c)
            enddo
         enddo
         do k=1,3
            do c=1,3
               jw4(k,c,p)=jd(k,c)-tm(3,k)*gv(c)-dde1*jn4(k,c,p)
            enddo
         enddo
         do k=1,3
            do c=1,3
               dd=0.d0
               do m=1,3
                  dd=dd+tm(1,m)*jw4(m,c,p)
               enddo
               je1(k,c)=(jw4(k,c,p)-tm(1,k)*dd)/dw
            enddo
         enddo
         do c=1,3
            je2(1,c)=tm(3,2)*je1(3,c)-tm(3,3)*je1(2,c)
     &           -tm(1,2)*jn4(3,c,p)+tm(1,3)*jn4(2,c,p)
            je2(2,c)=tm(3,3)*je1(1,c)-tm(3,1)*je1(3,c)
     &           -tm(1,3)*jn4(1,c,p)+tm(1,1)*jn4(3,c,p)
            je2(3,c)=tm(3,1)*je1(2,c)-tm(3,2)*je1(1,c)
     &           -tm(1,1)*jn4(2,c,p)+tm(1,2)*jn4(1,c,p)
         enddo
         do c=1,3
            do m=1,3
               dt(1,m,c,p)=je1(m,c)
               dt(2,m,c,p)=je2(m,c)
               dt(3,m,c,p)=jn4(m,c,p)
            enddo
            do m=1,3
               jv4(m,c,p)=jv(m,c)
            enddo
         enddo
      enddo
!
!     exv(k,e,c) = (e_e x e_c)_k
!
      do k=1,3
         do e=1,3
            do c=1,3
               exv(k,e,c)=0.d0
            enddo
         enddo
      enddo
      exv(1,2,3)=1.d0
      exv(2,3,1)=1.d0
      exv(3,1,2)=1.d0
      exv(1,3,2)=-1.d0
      exv(2,1,3)=-1.d0
      exv(3,2,1)=-1.d0
!
!     second derivatives per node pair (p,l)
!
      do p=1,nn
         do l=1,nn
!
!     d2nv(k,c,e): constant second derivative of the quadratic
!     normal direction nv
!
            do k=1,3
               do c=1,3
                  do e=1,3
                     ddnv(k,c,e)=0.d0
                  enddo
               enddo
            enddo
            do i=1,nn
               i1=i+1
               if(i1.gt.nn) i1=1
               i2=i1+1
               if(i2.gt.nn) i2=1
               cbp=0.d0
               if(i1.eq.p) cbp=-1.d0
               if(i.eq.p)  cbp= 1.d0
               cap=0.d0
               if(i2.eq.p) cap= 1.d0
               if(i1.eq.p) cap=-1.d0
               db1=0.d0
               if(i2.eq.l) db1= 1.d0
               if(i1.eq.l) db1=-1.d0
               da1=0.d0
               if(i1.eq.l) da1= 1.d0
               if(i.eq.l)  da1=-1.d0
               coef=cbp*db1+cap*da1
               if(coef.ne.0.d0) then
                  do e=1,3
                     do c=1,3
                        do k=1,3
                           ddnv(k,c,e)=ddnv(k,c,e)
     &                          +coef*exv(k,e,c)
                        enddo
                     enddo
                  enddo
               endif
            enddo
!
!     d2e3: normalization Hessian of e3 = nv/dn
!
            do c=1,3
               do e=1,3
                  s1=0.d0
                  s2=0.d0
                  s3=0.d0
                  s4=0.d0
                  do m=1,3
                     s1=s1+e3(m)*jv4(m,c,p)
                     s2=s2+e3(m)*jv4(m,e,l)
                     s3=s3+jn4(m,e,l)*jv4(m,c,p)
                     s4=s4+e3(m)*ddnv(m,c,e)
                  enddo
                  do k=1,3
                     va=(ddnv(k,c,e)-e3(k)*s4)/dn
                     vb=(jn4(k,e,l)*s1+e3(k)*s3)/dn
                     vc=s2*jn4(k,c,p)/dn
                     j2n(k,c,e)=va-vb-vc
                  enddo
               enddo
            enddo
!
!     d2w1: w1 = d1 - (d1.e3) e3
!
            dda=0.d0
            if(p.eq.2) dda=1.d0
            if(p.eq.1) dda=-1.d0
            ddb=0.d0
            if(l.eq.2) ddb=1.d0
            if(l.eq.1) ddb=-1.d0
            do c=1,3
               do e=1,3
                  d1e3a=0.d0
                  d1e3b=0.d0
                  do m=1,3
                     d1e3a=d1e3a+d1(m)*jn4(m,c,p)
                     d1e3b=d1e3b+d1(m)*jn4(m,e,l)
                  enddo
                  do k=1,3
                     s1=dda*jn4(c,e,l)+ddb*jn4(e,c,p)
                     do m=1,3
                        s1=s1+d1(m)*j2n(m,c,e)
                     enddo
                     j2w1(k,c,e)=-(s1*e3(k)
     &                    +(dda*e3(c)+d1e3a)*jn4(k,e,l)
     &                    +(ddb*e3(e)+d1e3b)*jn4(k,c,p)
     &                    +dde1*j2n(k,c,e))
                  enddo
               enddo
            enddo
!
!     d2e1: normalization Hessian of e1 = w1/dw
!
            do c=1,3
               do e=1,3
                  s1=0.d0
                  s2=0.d0
                  s3=0.d0
                  s4=0.d0
                  do m=1,3
                     s1=s1+e1(m)*jw4(m,c,p)
                     s2=s2+e1(m)*jw4(m,e,l)
                     s3=s3+dt(1,m,e,l)*jw4(m,c,p)
                     s4=s4+e1(m)*j2w1(m,c,e)
                  enddo
                  do k=1,3
                     va=(j2w1(k,c,e)-e1(k)*s4)/dw
                     vb=(dt(1,k,e,l)*s1+e1(k)*s3)/dw
                     vc=s2*dt(1,k,c,p)/dw
                     j2e1(k,c,e)=va-vb-vc
                  enddo
               enddo
            enddo
!
!     d2e2 = d2e3 x e1 + de3(a) x de1(b) + de3(b) x de1(a)
!          + e3 x d2e1
!
            do c=1,3
               do e=1,3
                  do k=1,3
                     j2e2(k,c,e)=j2n(2,c,e)*e1(3)
     &                    -j2n(3,c,e)*e1(2)
     &                    +jn4(2,c,p)*dt(1,3,e,l)
     &                    -jn4(3,c,p)*dt(1,2,e,l)
     &                    +jn4(2,e,l)*dt(1,3,c,p)
     &                    -jn4(3,e,l)*dt(1,2,c,p)
     &                    +e3(2)*j2e1(3,c,e)
     &                    -e3(3)*j2e1(2,c,e)
                     if(k.eq.2) j2e2(k,c,e)=j2n(3,c,e)*e1(1)
     &                    -j2n(1,c,e)*e1(3)
     &                    +jn4(3,c,p)*dt(1,1,e,l)
     &                    -jn4(1,c,p)*dt(1,3,e,l)
     &                    +jn4(3,e,l)*dt(1,1,c,p)
     &                    -jn4(1,e,l)*dt(1,3,c,p)
     &                    +e3(3)*j2e1(1,c,e)
     &                    -e3(1)*j2e1(3,c,e)
                     if(k.eq.3) j2e2(k,c,e)=j2n(1,c,e)*e1(2)
     &                    -j2n(2,c,e)*e1(1)
     &                    +jn4(1,c,p)*dt(1,2,e,l)
     &                    -jn4(2,c,p)*dt(1,1,e,l)
     &                    +jn4(1,e,l)*dt(1,2,c,p)
     &                    -jn4(2,e,l)*dt(1,1,c,p)
     &                    +e3(1)*j2e1(2,c,e)
     &                    -e3(2)*j2e1(1,c,e)
                     d2t(1,k,c,p,e,l)=j2e1(k,c,e)
                     d2t(2,k,c,p,e,l)=j2e2(k,c,e)
                     d2t(3,k,c,p,e,l)=j2n(k,c,e)
                  enddo
               enddo
            enddo
         enddo
      enddo
!
      RETURN
      END
!
!     ---------------------------------------------------------------
!     cora_kgeoloc: local geometric stiffness matrix of the
!     Green-Lagrange membrane correction,
!
!        K_geo = d f_geo / d u_loc
!
!     (analytic; f_geo is quadratic in u_loc, so K_geo is linear
!     in u_loc and symmetric - f_geo is an exact energy gradient).
!     Same Gauss integration and shape data as cora_fgeo, taken
!     on the REFERENCE local geometry xloc.
!
      SUBROUTINE cora_kgeoloc(xloc,uloc,nn,dm,kg)
!
      IMPLICIT NONE
!
      INTEGER nn,i,j,k,l,m,ig,kg2,kk,igp,jgp
      REAL*8 xloc(4,3),uloc(6*nn),dm(3,3),kg(6*nn,6*nn)
      REAL*8 gp(2),r,s,detJm,detinvJm
      REAL*8 Nrs(4),dNr(4),dNs(4),Jm(2,2),invJm(2,2)
      REAL*8 dNx(4),dNy(4),bm(3,24),g(6),q(3),ee(3),fn(3)
      REAL*8 amat(6,3),Gm(6,24),W(6,6)
      REAL*8 m1(3,24),m2(3,24),p1(6,24),p2(6,24),p3(6,24)
      REAL*8 dd,dd2,comp
!
      do i=1,6*nn
         do j=1,6*nn
            kg(i,j)=0.d0
         enddo
      enddo
!
      gp(1)=-0.577350269189626d0
      gp(2)=+0.577350269189626d0
!
      do igp=1,2
         do jgp=1,2
            r=gp(igp)
            s=gp(jgp)
            call us4_Ni(r,s,xloc,Nrs,dNr,dNs,Jm,invJm,detJm,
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
            do kk=1,6
               do ig=1,6*nn
                  Gm(kk,ig)=0.d0
               enddo
            enddo
            do k=1,nn
               do kk=1,6
                  comp=dble((kk+1)/2)
                  kg2=6*(k-1)+int(comp)
                  if(mod(kk,2).eq.1) then
                     Gm(kk,kg2)=dNx(k)
                  else
                     Gm(kk,kg2)=dNy(k)
                  endif
               enddo
            enddo
            do k=1,6
               g(k)=0.d0
               do ig=1,6*nn
                  g(k)=g(k)+Gm(k,ig)*uloc(ig)
               enddo
            enddo
!
            q(1)=g(1)*g(1)+g(3)*g(3)+g(5)*g(5)
            q(2)=g(2)*g(2)+g(4)*g(4)+g(6)*g(6)
            q(3)=g(1)*g(2)+g(3)*g(4)+g(5)*g(6)
!
            do k=1,3
               fn(k)=0.d0
               do ig=1,3
                  fn(k)=fn(k)+dm(k,ig)*(ee(ig)+0.5d0*q(ig))
               enddo
            enddo
!
!     amat(k,j) = dq_j/dg_k  (identical to cora_fgeo)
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
!
!     W(k,l) = sum_j d amat(k,j)/dg_l * fn_j
!
            do k=1,6
               do l=1,6
                  W(k,l)=0.d0
               enddo
            enddo
            W(1,1)=2.d0*fn(1)
            W(3,3)=2.d0*fn(1)
            W(5,5)=2.d0*fn(1)
            W(2,2)=2.d0*fn(2)
            W(4,4)=2.d0*fn(2)
            W(6,6)=2.d0*fn(2)
            W(1,2)=fn(3)
            W(2,1)=fn(3)
            W(3,4)=fn(3)
            W(4,3)=fn(3)
            W(5,6)=fn(3)
            W(6,5)=fn(3)
!
!     K_geo = int [ B^T dm (1/2 amat^T G)
!                 + G^T (1/2 W G + 1/2 amat dm B
!                        + 1/4 amat dm amat^T G) ] dA
!
            do j=1,3
               do ig=1,6*nn
                  dd=0.d0
                  do k=1,6
                     dd=dd+amat(k,j)*Gm(k,ig)
                  enddo
                  m1(j,ig)=0.5d0*dd
               enddo
            enddo
            do j=1,3
               do ig=1,6*nn
                  dd=0.d0
                  do k=1,3
                     dd=dd+dm(j,k)*m1(k,ig)
                  enddo
                  m2(j,ig)=dd
               enddo
            enddo
            do k=1,6
               do ig=1,6*nn
                  dd=0.d0
                  do l=1,6
                     dd=dd+W(k,l)*Gm(l,ig)
                  enddo
                  p1(k,ig)=0.5d0*dd
                  dd=0.d0
                  do j=1,3
                     dd=dd+amat(k,j)*(dm(j,1)*bm(1,ig)
     &                    +dm(j,2)*bm(2,ig)+dm(j,3)*bm(3,ig))
                  enddo
                  p2(k,ig)=0.5d0*dd
                  dd=0.d0
                  do j=1,3
                     dd2=0.d0
                     do l=1,3
                        dd2=dd2+dm(j,l)*m1(l,ig)
                     enddo
                     dd=dd+amat(k,j)*dd2
                  enddo
                  p3(k,ig)=0.5d0*dd
               enddo
            enddo
!
!     assemble
!
            do ig=1,6*nn
               do k=1,6*nn
                  dd=0.d0
                  do j=1,3
                     dd=dd+bm(j,k)*m2(j,ig)
                  enddo
                  kg(k,ig)=kg(k,ig)+dd*detJm
                  dd=0.d0
                  do l=1,6
                     dd=dd+Gm(l,k)*(p1(l,ig)+p2(l,ig)
     &                    +p3(l,ig))
                  enddo
                  kg(k,ig)=kg(k,ig)+dd*detJm
               enddo
            enddo
         enddo
      enddo
!
      RETURN
      END
!
!     ---------------------------------------------------------------
!     cora_tangenta: ANALYTIC consistent tangent of the
!     corotational internal force. Counterpart of cora_tangent
!     (element level finite differences); replaces the ~49
!     kinematic evaluations of the FD by ONE projector plus
!     closed-form second derivatives of the kinematic map:
!
!   K = P^T (K_loc + K_geo) P + H ,
!   H(a,b) = sum_c r_c d2uloc_c/dq_a dq_b ,
!   r = K_loc uloc + f_geo(uloc)
!
!     The Hessian blocks follow from the triad second derivatives
!     (cora_triadd) and the second derivatives of the exact
!     rotation extraction (chain rule on the SO(3) Jacobians via
!     cora_djac). All blocks are verified against the FD tangent
!     (tantest) and symbolically (doc/us45_cora_tangent_derivation).
!     Valid for the total formulation (iul=0) and for the
!     updated-Lagrangian mode (iul=1: the same parameter Jacobian
!     structure holds with the stored rotation r0).
!
      SUBROUTINE cora_tangenta(xd,x0,vl,nn,r0,iul,kloc,dm,
     &     stiff,lds)
!
      IMPLICIT NONE
!
      INTEGER nn,lds,iul,i,j,k,m,c,p,ia,ib,pa,pb,ka,kb,px,cx,dx
      REAL*8 xd(4,3),x0(4,3),vl(6,4),r0(3,3,4)
      REAL*8 kloc(6*nn,6*nn),dm(3,3),stiff(lds,6*nn)
      REAL*8 uloc(24),proj(24,24),tm(3,3),tm0(3,3)
      REAL*8 dt(3,3,3,4),d2t(3,3,3,4,3,4)
      REAL*8 cd(3),c0(3),dg(3),th(3),qm(3,3),rt(3,3),rw(3,3)
      REAL*8 xloc(4,3)
      REAL*8 omv(3,3,4),omi(3,4),ni(3,3,4),ai(3,3,4),ali(3,3,4)
      REAL*8 dni(3,3,3,4),daiNi(3,3,3,4)
      REAL*8 jl(3,3),jr(3,3),w1(3,3),w2(3,3),ed(3)
      REAL*8 fgeo(24),r(24),rloc(24,24),kg(24,24),a1(24,24)
      REAL*8 ga(3),gb(3),d2om(3),domv(3),wc(3,3)
      REAL*8 hv,hs,dd,dd2,nid(3),dij
!
!     projector, local displacements, frame derivatives
!
      call cora_projan(xd,x0,vl,nn,r0,iul,uloc,proj)
      call cora_triadd(xd,nn,tm,dt,d2t)
!
!     reference frame, centroids, reference local geometry
!
      call cora_axes(x0,nn,tm0)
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
      do i=1,3
         do k=1,3
            qm(i,k)=tm(1,i)*tm0(1,k)+tm(2,i)*tm0(2,k)
     &           +tm(3,i)*tm0(3,k)
         enddo
      enddo
      do i=1,nn
         do k=1,3
            dg(k)=x0(i,k)-c0(k)
         enddo
         do k=1,3
            xloc(i,k)=tm0(k,1)*dg(1)+tm0(k,2)*dg(2)
     &           +tm0(k,3)*dg(3)
         enddo
      enddo
!
!     frame rotation sensitivity omv(:,c,p) = vee(Dt_{p,c}^T tm)
!
      do p=1,nn
         do c=1,3
            do i=1,3
               do j=1,3
                  dd=0.d0
                  do m=1,3
                     dd=dd+dt(m,i,c,p)*tm(m,j)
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
!     per node: exact relative rotation omi, parameter Jacobian
!     ni, inverse right Jacobian ai, and their derivatives
!
      do i=1,nn
         do k=1,3
            th(k)=vl(3+k,i)
         enddo
         if(iul.eq.1) then
            call cora_expn(th,rt)
            call cora_mul3(rt,r0(1,1,i),rw)
            call cora_omr(rw,qm,omi(1,i))
         else
            call cora_om(th,qm,omi(1,i))
         endif
         call cora_jacob(omi(1,i),1.d0,jl)
         call cora_inv3(jl,ali(1,1,i))
         call cora_jacob(th,1.d0,jl)
         do k=1,3
            do m=1,3
               dd=0.d0
               do c=1,3
                  dd=dd+ali(k,c,i)*jl(c,m)
               enddo
               ni(k,m,i)=dd
            enddo
         enddo
         call cora_jacob(omi(1,i),-1.d0,jr)
         call cora_inv3(jr,ai(1,1,i))
!
!     dni(:,:,d,i) = d ni / dth_d
!       = ali (dJl(th).e_d) - ali (dJl(om).ni_d) ni
!
         do p=1,3
            ed(1)=0.d0
            ed(2)=0.d0
            ed(3)=0.d0
            ed(p)=1.d0
            do m=1,3
               nid(m)=ni(m,p,i)
            enddo
            call cora_djac(th,ed,1.d0,w1)
            call cora_djac(omi(1,i),nid,1.d0,w2)
            do k=1,3
               do m=1,3
                  dd=0.d0
                  do c=1,3
                     dd=dd+ali(k,c,i)*(w1(c,m)-w2(c,1)
     &                    *ni(1,m,i)-w2(c,2)*ni(2,m,i)
     &                    -w2(c,3)*ni(3,m,i))
                  enddo
                  dni(k,m,p,i)=dd
               enddo
            enddo
         enddo
      enddo
!
!     daiNi(:,:,d,i) = d ai / dth_d = -ai (dJm(om).ni_d) ai
!
      do i=1,nn
         do p=1,3
            do m=1,3
               nid(m)=ni(m,p,i)
            enddo
            call cora_djac(omi(1,i),nid,-1.d0,w1)
            do k=1,3
               do m=1,3
                  dd=0.d0
                  do c=1,3
                     do j=1,3
                        dd=dd+ai(k,c,i)*w1(c,j)*ai(j,m,i)
                     enddo
                  enddo
                  daiNi(k,m,p,i)=-dd
               enddo
            enddo
         enddo
      enddo
!
!     local residual and local tangent
!
      call cora_fgeo(xloc,uloc,nn,dm,fgeo)
      do i=1,6*nn
         dd=0.d0
         do j=1,6*nn
            dd=dd+kloc(i,j)*uloc(j)
         enddo
         r(i)=dd+fgeo(i)
      enddo
      call cora_kgeoloc(xloc,uloc,nn,dm,kg)
      do i=1,6*nn
         do j=1,6*nn
            rloc(i,j)=kloc(i,j)+kg(i,j)
         enddo
      enddo
!
!     stiff = P^T Rloc P
!
      do i=1,6*nn
         do j=1,6*nn
            dd=0.d0
            do m=1,6*nn
               dd=dd+rloc(i,m)*proj(m,j)
            enddo
            a1(i,j)=dd
         enddo
      enddo
      do i=1,6*nn
         do j=1,6*nn
            dd=0.d0
            do m=1,6*nn
               dd=dd+proj(m,i)*a1(m,j)
            enddo
            stiff(i,j)=dd
         enddo
      enddo
!
!     H term: H(a,b) = sum_c r_c d2uloc_c/dq_a dq_b
!
      do ia=1,6*nn
         pa=(ia-1)/6+1
         ka=ia-6*(pa-1)
         do ib=1,ia
            pb=(ib-1)/6+1
            kb=ib-6*(pb-1)
            hs=0.d0
!
!     translation rows (only trans-trans perturbations)
!
            if(ka.le.3.and.kb.le.3) then
               do i=1,nn
                  do k=1,3
                     hv=0.d0
                     do m=1,3
                        hv=hv+d2t(k,m,ka,pa,kb,pb)
     &                       *(xd(i,m)-cd(m))
                     enddo
                     dij=0.d0
                     if(i.eq.pb) dij=1.d0
                     hv=hv+dt(k,kb,ka,pa)*(dij-1.d0/dble(nn))
                     dij=0.d0
                     if(i.eq.pa) dij=1.d0
                     hv=hv+dt(k,ka,kb,pb)*(dij-1.d0/dble(nn))
                     hs=hs+r(6*(i-1)+k)*hv
                  enddo
               enddo
            endif
!
!     rotation rows of node i
!
            do i=1,nn
!
!     trans-trans perturbations
!
               if(ka.le.3.and.kb.le.3) then
                  do m=1,3
                     dd=0.d0
                     do c=1,3
                        dd=dd-ai(m,c,i)*omv(c,ka,pa)
                     enddo
                     ga(m)=dd
                     dd=0.d0
                     do c=1,3
                        dd=dd-ai(m,c,i)*omv(c,kb,pb)
                     enddo
                     gb(m)=dd
                  enddo
!
!     domv(kb,pb)/dxd(pa,ka) =
!     vee(d2t(:,:,ka,pa,kb,pb)^T tm + dt(:,:,ka,pa)^T dt(:,:,kb,pb))
!
                  do m=1,3
                     do c=1,3
                        dd=0.d0
                        do p=1,3
                           dd=dd+d2t(p,m,ka,pa,kb,pb)*tm(p,c)
     &                          +dt(p,m,ka,pa)*dt(p,c,kb,pb)
                        enddo
                        wc(m,c)=dd
                     enddo
                  enddo
                  domv(1)=0.5d0*(wc(3,2)-wc(2,3))
                  domv(2)=0.5d0*(wc(1,3)-wc(3,1))
                  domv(3)=0.5d0*(wc(2,1)-wc(1,2))
!
!     d2om = -( dai_map(gb) omv_a + ai domv )
!     with dai_map(gb) = -ai (dJm(om).gb) ai
!
                  call cora_djac(omi(1,i),gb,-1.d0,w1)
                  do m=1,3
                     do c=1,3
                        dd=0.d0
                        do j=1,3
                           do p=1,3
                              dd=dd+ai(m,j,i)*w1(j,p)
     &                             *ai(p,c,i)
                           enddo
                        enddo
                        w2(m,c)=dd
                     enddo
                  enddo
                  do m=1,3
                     dd=0.d0
                     dd2=0.d0
                     do c=1,3
                        dd=dd+w2(m,c)*omv(c,ka,pa)
                        dd2=dd2-ai(m,c,i)*domv(c)
                     enddo
                     d2om(m)=dd+dd2
                  enddo
                  do k=1,3
                     hv=0.d0
                     do m=1,3
                        hv=hv+d2t(k,m,ka,pa,kb,pb)*omi(m,i)
     &                       +dt(k,m,ka,pa)*gb(m)
     &                       +dt(k,m,kb,pb)*ga(m)
     &                       +tm(k,m)*d2om(m)
                     enddo
                     hs=hs+r(6*(i-1)+3+k)*hv
                  enddo
               endif
!
!     mixed trans-rot perturbations (only if the rotation dof
!     belongs to this node)
!
               if((ka.le.3.and.kb.gt.3.and.pb.eq.i).or.
     &              (ka.gt.3.and.kb.le.3.and.pa.eq.i)) then
                  if(ka.le.3) then
                     px=pa
                     cx=ka
                     dx=kb-3
                  else
                     px=pb
                     cx=kb
                     dx=ka-3
                  endif
                  do k=1,3
                     hv=0.d0
                     do m=1,3
                        dd=0.d0
                        do c=1,3
                           dd=dd+daiNi(m,c,dx,i)*omv(c,cx,px)
                        enddo
                        hv=hv+dt(k,m,cx,px)*ni(m,dx,i)
     &                       -tm(k,m)*dd
                     enddo
                     hs=hs+r(6*(i-1)+3+k)*hv
                  enddo
               endif
!
!     rot-rot perturbations (only if both belong to this node)
!
               if(ka.gt.3.and.kb.gt.3.and.pa.eq.pb
     &              .and.pa.eq.i) then
                  do k=1,3
                     hv=0.d0
                     do m=1,3
                        hv=hv+tm(k,m)*dni(m,ka-3,kb-3,i)
                     enddo
                     hs=hs+r(6*(i-1)+3+k)*hv
                  enddo
               endif
            enddo
            stiff(ia,ib)=stiff(ia,ib)+hs
            if(ib.ne.ia) stiff(ib,ia)=stiff(ib,ia)+hs
         enddo
      enddo
!
      RETURN
      END
