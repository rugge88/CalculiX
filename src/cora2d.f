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
!        K_tangent = tm^T K_local tm
!        f_int     = tm^T (K_local u_local)
!
!     with tm/tm0 the current/reference element frame (rows = local
!     axes in global components) and axial() the rotation vector of
!     the relative frame rotation. Rigid translations and rotations
!     of the element produce u_loc = 0, hence no spurious internal
!     forces, while the local stiffness matrix remains the small
!     strain one.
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
      REAL*8 r(3,3),q4,sv(3),tr,phi,sn,dd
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
!
!     quaternion extraction of the rotation vector (robust also
!     for rotations close to 180 degrees)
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
      phi=2.d0*dacos(dmin1(q4,1.d0))
      if(sn.lt.1.d-8.or.phi.lt.1.d-8) then
         do i=1,3
            psi(i)=0.d0
         enddo
         return
      endif
!     sv = sin(phi/2) * unit axis  ->  psi = phi * unit axis
      dd=phi/sn
      do i=1,3
         psi(i)=dd*sv(i)
      enddo
!
      RETURN
      END
!
!     ---------------------------------------------------------------
!     cora_setup: frame, transformation, reference geometry and
!     corotational local displacements
!
      SUBROUTINE cora_setup(xd,x0,vl,nn,tm,tmg,xloc,uloc)
!
      IMPLICIT NONE
!
      INTEGER nn,i,k
      REAL*8 xd(4,3),x0(4,3),vl(6,4)
      REAL*8 tm(3,3),tmg(6*nn,6*nn),xloc(4,3),uloc(6*nn)
      REAL*8 tm0(3,3),cd(3),c0(3),dg(3),ddv(3),psi(3),th(3)
!
!     reference and current element frame
!
      call cora_axes(x0,nn,tm0)
      call cora_axes(xd,nn,tm)
      call cora_tmg(tm,nn,tmg)
!
!     relative frame rotation (global components)
!
      call cora_psi(tm,tm0,psi)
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
            th(k)=vl(3+k,i)-psi(k)
         enddo
!
!     reference geometry in the reference frame (constant)
!
         do k=1,3
            xloc(i,k)=tm0(k,1)*dg(1)+tm0(k,2)*dg(2)+tm0(k,3)*dg(3)
!
!     local translations: deformed local position minus reference
!     local position (rigid translation and rotation filtered)
!
            uloc(6*(i-1)+k)=tm(k,1)*ddv(1)+tm(k,2)*ddv(2)
     &           +tm(k,3)*ddv(3)-xloc(i,k)
!
!     local rotations: nodal rotation relative to the frame rotation
!
            uloc(6*(i-1)+3+k)=tm(k,1)*th(1)+tm(k,2)*th(2)
     &           +tm(k,3)*th(3)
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
      SUBROUTINE cora_projuloc(xd,x0,vl,nn,uloc,proj)
!
      IMPLICIT NONE
!
      INTEGER nn,i,j,k,idof,node
      REAL*8 xd(4,3),x0(4,3),vl(6,4)
      REAL*8 uloc(6*nn),proj(6*nn,6*nn)
      REAL*8 tm(3,3),tmg(6*nn,6*nn),xloc(4,3),ulp(6*nn),ulm(6*nn)
      REAL*8 xdp(4,3),xdm(4,3),vlp(6,4),vlm(6,4)
      REAL*8 ht,hr,h,dd
!
      call cora_setup(xd,x0,vl,nn,tm,tmg,xloc,uloc)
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
         call cora_setup(xdp,x0,vlp,nn,tm,tmg,xloc,ulp)
         call cora_setup(xdm,x0,vlm,nn,tm,tmg,xloc,ulm)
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
!     cora_fint: corotational internal force vector
!     f_int = P^T (K_local u_local), with P the corotational
!     projector; this is the derivative of the local strain energy
!     with respect to the global degrees of freedom (conservative
!     formulation, self equilibrated for rigid body motions)
!
      SUBROUTINE cora_fint(xd,x0,vl,nn,kloc,fint)
!
      IMPLICIT NONE
!
      INTEGER nn
      REAL*8 xd(4,3),x0(4,3),vl(6,4)
      REAL*8 kloc(6*nn,6*nn),fint(6*nn)
      REAL*8 uloc(6*nn),proj(6*nn,6*nn)
!
      call cora_projuloc(xd,x0,vl,nn,uloc,proj)
      fint=matmul(transpose(proj),matmul(kloc,uloc))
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
      SUBROUTINE cora_tangent(xd,x0,vl,nn,kloc,stiff,lds)
!
      IMPLICIT NONE
!
      INTEGER nn,lds,i,j,k,idof,node
      REAL*8 xd(4,3),x0(4,3),vl(6,4)
      REAL*8 kloc(6*nn,6*nn),stiff(lds,6*nn)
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
         call cora_fint(xdp,x0,vlp,nn,kloc,fp)
         call cora_fint(xdm,x0,vlm,nn,kloc,fm)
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
