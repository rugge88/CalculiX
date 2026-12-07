!     CalculiX - A 3-dimensional finite element program
!              Copyright (C) 1998-2019 Guido Dhondt
!
!     This program is free software; you can redistribute it and/or
!     modify it under the terms of the GNU General Public License
!     as published by the Free Software Foundation(version 2);
!
!     This program is distributed in the hope that it will be useful,
!     but WITHOUT ANY WARRANTY; without even the implied
!     MERCHANTABILITY or FITNESS OF PURPOSE. See the
!     GNU General Public License for more details.
!
!     You should have received a copy of the GNU General Public License
!     along with this program; if not, write to the Free Software
!     Foundation, Inc., 675 Mass Ave, Cambridge, MA 02139, USA.
!
!     corotational utilities for the U1 3D Timoshenko beam user
!     element (two nodes, six degrees of freedom per node),
!     following the element independent corotational approach of
!     cora2d.f (Rankin/Brogan type, cf. also Garcea et al.):
!
!        frame: e1 along the deformed chord, e2 the projection of
!               the mean-rotated section 1-direction
!               nbar = exp((th1+th2)/2 ^) n1 onto the plane
!               orthogonal to e1, e3 = e1 x e2
!        u_loc,tra = tm (xd - cd) - tm0 (x0 - c0)
!        u_loc,rot = tm om_i, om_i = axial(exp(th_i^) qm^T),
!                   qm = tm tm0^T
!        f_int   = P^T (K_loc u_loc + f_geo(u_loc))
!        K_tan   = d f_int / d (u)      (consistent tangent)
!
!     with P = du_loc/du the analytic corotational projector (the
!     frame of a two node beam depends on the chord direction only,
!     so its Jacobians are much simpler than the shell ones; the
!     rotation extraction and the SO(3) Jacobians are reused from
!     cora2d.f). Rigid translations and rotations produce
!     u_loc = 0, hence no spurious internal forces: the frame
!     follows the mean nodal rotation (objectivity). The mean
!     rotation of the section direction is filtered out, while
!     the relative rotation of the nodes about the beam axis is
!     a physical local rotation, which is what carries the
!     torsion (Wagner energy).
!
!     The local Green-Lagrange upgrade of the axial strain
!
!        eps = eps_lin + 1/2 (v'^2 + w'^2)
!
!     adds the geometric stiffness: softening under compression,
!     hardening under tension, limit points and post-buckling. The
!     Wagner term 1/2 (I_p/A) E A eps phi'^2 couples the axial
!     force with the twist (torsional geometric stiffness).
!     cora_fgeo_u1 is the exact derivative of this energy, so the
!     internal force is conservative.
!
!     ---------------------------------------------------------------
!     kloc_u1: local (small strain) stiffness matrix of the U1
!     element (Luo, consistent shape functions) - identical to the
!     linear path of e_c3d_u1
!
      SUBROUTINE kloc_u1(a,xi11,xi22,xk,xtors,e,un,dl,kloc)
!
      IMPLICIT NONE
!
      INTEGER i,j
      REAL*8 a,xi11,xi22,xk,xtors,e,un,dl,um
      REAL*8 kloc(12,12),y1,y2,y3,z1,z2,z3,dd
!
      um=e/(1.d0+un)
      um=um/2.d0
      y1=xk*um*a*e*xi11*(12.d0*e*xi11+xk*um*a*dl*dl)
      y2=(12.d0*e*xi11-xk*um*a*dl*dl)**2
      y3=4.d0*e*xi11*((xk*um*a)**2*dl**4+
     &     3.d0*xk*um*a*dl*dl*e*xi11+
     &     36.d0*(e*xi11)**2)
      z1=xk*um*a*e*xi22*(12.d0*e*xi22+xk*um*a*dl*dl)
      z2=(12.d0*e*xi22-xk*um*a*dl*dl)**2
      z3=4.d0*e*xi22*((xk*um*a)**2*dl**4+
     &     3.d0*xk*um*a*dl*dl*e*xi22+
     &     36.d0*(e*xi22)**2)
!
      do i=1,12
         do j=1,12
            kloc(i,j)=0.d0
         enddo
      enddo
!
      kloc(1,1)=e*a/dl
      kloc(1,7)=-kloc(1,1)
      kloc(2,2)=12.d0*y1/(dl*y2)
      kloc(2,6)=6.d0*y1/y2
      kloc(2,8)=-kloc(2,2)
      kloc(2,12)=kloc(2,6)
      kloc(3,3)=12.d0*z1/(dl*z2)
      kloc(3,5)=-6.d0*z1/z2
      kloc(3,9)=-kloc(3,3)
      kloc(3,11)=kloc(3,5)
      kloc(4,4)=um*xtors/dl
      kloc(4,10)=-kloc(4,4)
      kloc(5,5)=z3/(dl*z2)
      kloc(5,9)=6.d0*z1/z2
      kloc(5,11)=-2.d0*e*xi22*(72.d0*(e*xi22)**2-
     &     (xk*um*a)**2*dl**4-
     &     30.d0*xk*um*a*dl*dl*e*xi22)/(dl*z2)
      kloc(6,6)=y3/(dl*y2)
      kloc(6,8)=-6.d0*y1/y2
      kloc(6,12)=-2.d0*e*xi11*(-(xk*um*a)**2*dl**4-
     &     30.d0*xk*um*a*dl*dl*e*xi11+
     &     72.d0*(e*xi11)**2)/(dl*y2)
      kloc(7,7)=kloc(1,1)
      kloc(8,8)=kloc(2,2)
      kloc(8,12)=-6.d0*y1/y2
      kloc(9,9)=kloc(3,3)
      kloc(9,11)=6.d0*z1/z2
      kloc(10,10)=kloc(4,4)
      kloc(11,11)=kloc(5,5)
      kloc(12,12)=kloc(6,6)
!
!     symmetrize
!
      do i=1,12
         do j=1,12
            if(j.gt.i) then
               dd=kloc(i,j)+kloc(j,i)
               kloc(i,j)=dd
               kloc(j,i)=dd
            endif
         enddo
      enddo
!
      RETURN
      END
!
!     ---------------------------------------------------------------
!     cora_axes_u1: element frame from the nodal coordinates and
!     the (fixed) section 1-direction n1. Returns tm (columns =
!     local axes in global components), the chord length dl and
!     the norm of the projected section direction.
!
      SUBROUTINE cora_axes_u1(xd,n1,tm,dl,dm)
!
      IMPLICIT NONE
!
      INTEGER k
      REAL*8 xd(2,3),n1(3),tm(3,3),dl,dm
      REAL*8 d(3),m(3),dd
!
      do k=1,3
         d(k)=xd(2,k)-xd(1,k)
      enddo
      dl=dsqrt(d(1)*d(1)+d(2)*d(2)+d(3)*d(3))
      do k=1,3
         tm(1,k)=d(k)/dl
      enddo
      dd=0.d0
      do k=1,3
         dd=dd+n1(k)*tm(1,k)
      enddo
      do k=1,3
         m(k)=n1(k)-dd*tm(1,k)
      enddo
      dm=dsqrt(m(1)*m(1)+m(2)*m(2)+m(3)*m(3))
      do k=1,3
         tm(2,k)=m(k)/dm
      enddo
      tm(3,1)=tm(1,2)*tm(2,3)-tm(1,3)*tm(2,2)
      tm(3,2)=tm(1,3)*tm(2,1)-tm(1,1)*tm(2,3)
      tm(3,3)=tm(1,1)*tm(2,2)-tm(1,2)*tm(2,1)
!
      RETURN
      END
!
!     ---------------------------------------------------------------
!     cora_setup_u1: corotational local displacement vector
!     (translations relative to the chord midpoint, rotations via
!     the exact relative rotation extraction of cora2d.f)
!
      SUBROUTINE cora_setup_u1(xd,x0,vl,n1,tm0,tm,qm,uloc)
!
      IMPLICIT NONE
!
      INTEGER i,k
      REAL*8 xd(2,3),x0(2,3),vl(6,2),n1(3)
      REAL*8 tm0(3,3),tm(3,3),qm(3,3),uloc(12)
      REAL*8 cd(3),c0(3),dg(3),ddv(3),th(3),om(3),dl,dm
      REAL*8 thb(3),rtb(3,3),nbar(3)
!
      do k=1,3
         thb(k)=0.5d0*(vl(3+k,1)+vl(3+k,2))
      enddo
      call cora_expn(thb,rtb)
      do k=1,3
         nbar(k)=rtb(k,1)*n1(1)+rtb(k,2)*n1(2)+rtb(k,3)*n1(3)
      enddo
      call cora_axes_u1(xd,nbar,tm,dl,dm)
!
      do i=1,3
         do k=1,3
            qm(i,k)=tm(1,i)*tm0(1,k)+tm(2,i)*tm0(2,k)
     &           +tm(3,i)*tm0(3,k)
         enddo
      enddo
!
      do k=1,3
         cd(k)=0.5d0*(xd(1,k)+xd(2,k))
         c0(k)=0.5d0*(x0(1,k)+x0(2,k))
      enddo
!
      do i=1,2
         do k=1,3
            dg(k)=x0(i,k)-c0(k)
            ddv(k)=xd(i,k)-cd(k)
            th(k)=vl(3+k,i)
         enddo
         call cora_om(th,qm,om)
         do k=1,3
            uloc(6*(i-1)+k)=tm(k,1)*ddv(1)+tm(k,2)*ddv(2)
     &           +tm(k,3)*ddv(3)
     &           -(tm0(k,1)*dg(1)+tm0(k,2)*dg(2)
     &           +tm0(k,3)*dg(3))
            uloc(6*(i-1)+3+k)=tm(k,1)*om(1)+tm(k,2)*om(2)
     &           +tm(k,3)*om(3)
         enddo
      enddo
!
      RETURN
      END
!
!     ---------------------------------------------------------------
!     cora_projan_u1: corotational local displacements and their
!     analytic derivatives with respect to the global degrees of
!     freedom (the projector). The frame Jacobians are those of
!     the chord direction and of the projected section direction;
!     the rotation blocks are the exact SO(3) chains of cora2d.f:
!        d om / d theta = J_l(om)^-1 J_l(theta)
!        d om / d x     = -J_r(om)^-1 vee(Dt^T tm)
!
      SUBROUTINE cora_projan_u1(xd,x0,vl,n1,uloc,proj)
!
      IMPLICIT NONE
!
      INTEGER i,j,k,c,m,c2
      REAL*8 xd(2,3),x0(2,3),vl(6,2),n1(3)
      REAL*8 uloc(12),proj(12,12)
      REAL*8 tm0(3,3),tm(3,3),qm(3,3)
      REAL*8 cd(3),c0(3),dg(3),ddv(3),th(3),om(3)
      REAL*8 dl,dm,dd,dij
      REAL*8 jd(3,3),je1(3,3),jm(3,3),je2(3,3),je3(3,3)
      REAL*8 dt(3,3,3,2),omv(3,3,2),wc(3,3)
      REAL*8 jl(3,3),jr(3,3),ni(3,3,2),ai(3,3,2)
      REAL*8 omi(3,2),vv(3)
      REAL*8 e1(3),e2(3),e3(3),nbe1
      REAL*8 thb(3),rtb(3,3),nbar(3),dphi(3),dnb(3),dw(3)
      REAL*8 de2(3),de3(3)
      REAL*8 dtth(3,3,3,2),omvth(3,3,2)
!
!     mean rotation frame direction nbar = exp(thb^) n1 with
!     thb = (th1 + th2)/2, so that rigid body rotations are
!     filtered exactly (objectivity)
!
      do k=1,3
         thb(k)=0.5d0*(vl(3+k,1)+vl(3+k,2))
      enddo
      call cora_expn(thb,rtb)
      do k=1,3
         nbar(k)=rtb(k,1)*n1(1)+rtb(k,2)*n1(2)+rtb(k,3)*n1(3)
      enddo
!
      call cora_axes_u1(x0,n1,tm0,dl,dm)
      call cora_axes_u1(xd,nbar,tm,dl,dm)
!
      do i=1,3
         do k=1,3
            qm(i,k)=tm(1,i)*tm0(1,k)+tm(2,i)*tm0(2,k)
     &           +tm(3,i)*tm0(3,k)
         enddo
      enddo
!
      do k=1,3
         cd(k)=0.5d0*(xd(1,k)+xd(2,k))
         c0(k)=0.5d0*(x0(1,k)+x0(2,k))
      enddo
!
!     local displacements (identical to cora_setup_u1)
!
      do i=1,2
         do k=1,3
            dg(k)=x0(i,k)-c0(k)
            ddv(k)=xd(i,k)-cd(k)
            th(k)=vl(3+k,i)
         enddo
         call cora_om(th,qm,omi(1,i))
         do k=1,3
            uloc(6*(i-1)+k)=tm(k,1)*ddv(1)+tm(k,2)*ddv(2)
     &           +tm(k,3)*ddv(3)
     &           -(tm0(k,1)*dg(1)+tm0(k,2)*dg(2)
     &           +tm0(k,3)*dg(3))
            uloc(6*(i-1)+3+k)=tm(k,1)*omi(1,i)+tm(k,2)*omi(2,i)
     &           +tm(k,3)*omi(3,i)
         enddo
      enddo
!
!     frame ingredients
!
      do k=1,3
         e1(k)=tm(1,k)
         e2(k)=tm(2,k)
         e3(k)=tm(3,k)
      enddo
      nbe1=0.d0
      do k=1,3
         nbe1=nbe1+nbar(k)*e1(k)
      enddo
!
!     frame Jacobians per node p and coordinate c
!
      do j=1,2
         do c=1,3
!
!     Jd = (delta_2p - delta_1p) I
!
            do k=1,3
               do m=1,3
                  jd(k,m)=0.d0
               enddo
            enddo
            if(j.eq.2) jd(c,c)=1.d0
            if(j.eq.1) jd(c,c)=-1.d0
!
!     Je1 = (I - e1 e1^T) Jd / dl
!
            do k=1,3
               dd=0.d0
               do m=1,3
                  dd=dd+e1(m)*jd(m,k)
               enddo
               do m=1,3
                  je1(m,k)=(jd(m,k)-e1(m)*dd)/dl
               enddo
            enddo
!
!     Jm = -e1 (nbar^T Je1) - (nbar.e1) Je1
!
            do k=1,3
               do m=1,3
                  dd=0.d0
                  do c2=1,3
                     dd=dd+nbar(c2)*je1(c2,m)
                  enddo
                  jm(k,m)=-e1(k)*dd-nbe1*je1(k,m)
               enddo
            enddo
!
!     Je2 = (I - e2 e2^T) Jm / |m|
!
            do k=1,3
               do m=1,3
                  dd=0.d0
                  do c2=1,3
                     dd=dd+e2(c2)*jm(c2,m)
                  enddo
                  je2(k,m)=(jm(k,m)-e2(k)*dd)/dm
               enddo
            enddo
!
!     Je3 = Je1 x e2 + e1 x Je2
!
            do m=1,3
               je3(1,m)=je1(2,m)*e2(3)-je1(3,m)*e2(2)
     &              +e1(2)*je2(3,m)-e1(3)*je2(2,m)
               je3(2,m)=je1(3,m)*e2(1)-je1(1,m)*e2(3)
     &              +e1(3)*je2(1,m)-e1(1)*je2(3,m)
               je3(3,m)=je1(1,m)*e2(2)-je1(2,m)*e2(1)
     &              +e1(1)*je2(2,m)-e1(2)*je2(1,m)
            enddo
!
            do m=1,3
               dt(1,m,c,j)=je1(m,c)
               dt(2,m,c,j)=je2(m,c)
               dt(3,m,c,j)=je3(m,c)
            enddo
!
!     frame rotation sensitivity: vee(Dt_c^T tm)
!
            do i=1,3
               do k=1,3
                  wc(i,k)=0.d0
                  do m=1,3
                     wc(i,k)=wc(i,k)+dt(m,i,c,j)*tm(m,k)
                  enddo
               enddo
            enddo
            omv(1,c,j)=0.5d0*(wc(3,2)-wc(2,3))
            omv(2,c,j)=0.5d0*(wc(1,3)-wc(3,1))
            omv(3,c,j)=0.5d0*(wc(2,1)-wc(1,2))
         enddo
      enddo
!
!     theta-driven frame Jacobians: thb = (th1+th2)/2, so each
!     nodal rotation contributes with weight 1/2 through
!     dnbar = -nbar^ (J_l(thb)/2) dth_j
!
      call cora_jacob(thb,1.d0,jl)
      do j=1,2
         do c=1,3
            do k=1,3
               dphi(k)=0.5d0*jl(k,c)
            enddo
            dnb(1)=nbar(3)*dphi(2)-nbar(2)*dphi(3)
            dnb(2)=nbar(1)*dphi(3)-nbar(3)*dphi(1)
            dnb(3)=nbar(2)*dphi(1)-nbar(1)*dphi(2)
            dd=0.d0
            do k=1,3
               dd=dd+dnb(k)*e1(k)
            enddo
            do k=1,3
               dw(k)=dnb(k)-dd*e1(k)
            enddo
            dd=0.d0
            do k=1,3
               dd=dd+dw(k)*e2(k)
            enddo
            do k=1,3
               de2(k)=(dw(k)-dd*e2(k))/dm
            enddo
            de3(1)=e1(2)*de2(3)-e1(3)*de2(2)
            de3(2)=e1(3)*de2(1)-e1(1)*de2(3)
            de3(3)=e1(1)*de2(2)-e1(2)*de2(1)
            do m=1,3
               dtth(1,m,c,j)=0.d0
               dtth(2,m,c,j)=de2(m)
               dtth(3,m,c,j)=de3(m)
            enddo
            do i=1,3
               do k=1,3
                  wc(i,k)=0.d0
                  do m=1,3
                     wc(i,k)=wc(i,k)+dtth(m,i,c,j)*tm(m,k)
                  enddo
               enddo
            enddo
            omvth(1,c,j)=0.5d0*(wc(3,2)-wc(2,3))
            omvth(2,c,j)=0.5d0*(wc(1,3)-wc(3,1))
            omvth(3,c,j)=0.5d0*(wc(2,1)-wc(1,2))
         enddo
      enddo
!
!     exact rotation blocks per node
!
      do i=1,2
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
      do i=1,12
         do j=1,12
            proj(i,j)=0.d0
         enddo
      enddo
      do i=1,2
         do j=1,2
            dij=0.d0
            if(i.eq.j) dij=1.d0
            do k=1,3
               ddv(k)=xd(i,k)-cd(k)
            enddo
            do c=1,3
!     omv/omvth are the frame rotation increments in global
!     components (vee of dRf Rf^T), used directly
               do k=1,3
                  dd=tm(k,c)*(dij-0.5d0)
                  do m=1,3
                     dd=dd+dt(k,m,c,j)*ddv(m)
                  enddo
                  proj(6*(i-1)+k,6*(j-1)+c)=dd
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
!     translation rows w.r.t. rotations (frame twist)
                  dd=0.d0
                  do m=1,3
                     dd=dd+dtth(k,m,c,j)*ddv(m)
                  enddo
                  proj(6*(i-1)+k,6*(j-1)+3+c)=dd
!     rotation rows w.r.t. rotations (frame + direct)
                  dd=0.d0
                  do m=1,3
                     vv(m)=0.d0
                     do c2=1,3
                        vv(m)=vv(m)-ai(m,c2,i)*omvth(c2,c,j)
                     enddo
                  enddo
                  do m=1,3
                     dd=dd+dtth(k,m,c,j)*omi(m,i)+tm(k,m)*vv(m)
                  enddo
                  do m=1,3
                     dd=dd+tm(k,m)*ni(m,c,i)*dij
                  enddo
                  proj(6*(i-1)+3+k,6*(j-1)+3+c)=dd
               enddo
            enddo
         enddo
      enddo
!
      RETURN
      END
!
!     ---------------------------------------------------------------
!     cora_fgeo_u1: exact gradient of the local second order
!     (geometric) energy
!
!        U_geo = 1/2 int E A [(eps + 1/2 q)^2 - eps^2] dx
!             + 1/2 int (I_p/A) E A (eps + 1/2 q) phi'^2 dx
!
!     with eps the linear axial strain, q = v'^2 + w'^2 the
!     quadratic form of the transverse slope and phi' the twist.
!     The transverse slope is the LINEAR INTERPOLATION OF THE
!     LOCAL SECTION ROTATIONS (not the slope of the consistent
!     displacement field of the linear path: that field is an
!     auxiliary construction whose end slopes are not physical,
!     sympy_check.py block C shows it destroys the exact
!     cancellation of the chord foreshortening
!     -th^2/6 + 1/2<v'^2> = O(th^4), i.e. objectivity).
!     Two point Gauss integration along the reference chord.
!
      SUBROUTINE cora_fgeo_u1(uloc,a,xi11,xi22,xk,e,un,dl0,fgeo)
!
      IMPLICIT NONE
!
      INTEGER i,j,k
      REAL*8 uloc(12),a,xi11,xi22,xk,e,un,dl0,fgeo(12)
      REAL*8 xip,eps,q,vp,wp,phip,s1
      REAL*8 gu(12),gv(12),gw(12)
      REAL*8 xi,um,dd,wg
!
      um=e/(1.d0+un)
      um=um/2.d0
      xip=xi11+xi22
!
      do i=1,12
         fgeo(i)=0.d0
      enddo
!
      do k=1,2
         if(k.eq.1) then
            xi=-0.5773502691896256d0
         else
            xi=0.5773502691896256d0
         endif
         wg=0.5d0*dl0
         do i=1,12
            gu(i)=0.d0
            gv(i)=0.d0
            gw(i)=0.d0
         enddo
         gu(1)=-1.d0/dl0
         gu(7)=1.d0/dl0
         gv(6)=(1.d0-xi)/2.d0
         gv(12)=(1.d0+xi)/2.d0
         gw(5)=-(1.d0-xi)/2.d0
         gw(11)=-(1.d0+xi)/2.d0
!
         eps=0.d0
         vp=0.d0
         wp=0.d0
         do i=1,12
            eps=eps+gu(i)*uloc(i)
            vp=vp+gv(i)*uloc(i)
            wp=wp+gw(i)*uloc(i)
         enddo
         phip=(uloc(10)-uloc(4))/dl0
         s1=eps+0.5d0*(vp*vp+wp*wp)
!
!     dU_geo/du_loc at this Gauss point:
!     E A s1 (gu + v' gv + w' gw) - E A eps gu     (axial)
!     + E I_p [ 1/2 (gu + v' gv + w' gw) phi'^2
!             + s1 phi' gphi ]                     (Wagner)
!
         do i=1,12
            dd=gu(i)+vp*gv(i)+wp*gw(i)
            fgeo(i)=fgeo(i)+wg*(
     &           e*a*(s1*dd-eps*gu(i))
     &           +e*xip*(0.5d0*dd*phip*phip))
         enddo
         fgeo(4)=fgeo(4)+wg*(-e*xip*s1*phip/dl0)
         fgeo(10)=fgeo(10)+wg*(e*xip*s1*phip/dl0)
      enddo
!
      RETURN
      END
!
!     ---------------------------------------------------------------
!     cora_fint_u1: conservative corotational internal force
!     f = P^T (K_loc u_loc + f_geo)
!
!
!     ---------------------------------------------------------------
!     cora_kgloc_u1: exact Hessian of the local geometric energy
!     cora_fgeo_u1 is the exact gradient of U_geo, this is its
!     exact (analytic, finite-difference-free) second derivative:
!
!     Kg_ij = sum_g wg { E A [ dd_i dd_j + s1 (gv_i gv_j + gw_i gw_j)
!                               - gu_i gu_j ]
!             + E Ip [ 1/2 (gv_i gv_j + gw_i gw_j) phi'^2
!                     + dd_i phi' gphi_j + dd_j phi' gphi_i
!                     + s1 gphi_i gphi_j ] }
!
!     with dd_i = d s1/d u_i, gu/gv/gw/gphi the field derivatives
!     of eps, v', w' and phi'. Verified symbolically against the
!     sympy Hessian of U_geo (sympy_check.py block C2).
!
      SUBROUTINE cora_kgloc_u1(uloc,a,xi11,xi22,e,un,dl0,kg)
!
      IMPLICIT NONE
!
      INTEGER i,j,k
      REAL*8 uloc(12),a,xi11,xi22,e,un,dl0,kg(12,12)
      REAL*8 xip,eps,vp,wp,phip,s1,wg,xi,dd
      REAL*8 gu(12),gv(12),gw(12),gph(12),ddv(12)
!
      xip=xi11+xi22
      do i=1,12
         gph(i)=0.d0
         do j=1,12
            kg(i,j)=0.d0
         enddo
      enddo
      gph(4)=-1.d0/dl0
      gph(10)=1.d0/dl0
!
      do k=1,2
         if(k.eq.1) then
            xi=-0.5773502691896256d0
         else
            xi=0.5773502691896256d0
         endif
         wg=0.5d0*dl0
         do i=1,12
            gu(i)=0.d0
            gv(i)=0.d0
            gw(i)=0.d0
         enddo
         gu(1)=-1.d0/dl0
         gu(7)=1.d0/dl0
         gv(6)=(1.d0-xi)/2.d0
         gv(12)=(1.d0+xi)/2.d0
         gw(5)=-(1.d0-xi)/2.d0
         gw(11)=-(1.d0+xi)/2.d0
         eps=0.d0
         vp=0.d0
         wp=0.d0
         phip=0.d0
         do i=1,12
            eps=eps+gu(i)*uloc(i)
            vp=vp+gv(i)*uloc(i)
            wp=wp+gw(i)*uloc(i)
            phip=phip+gph(i)*uloc(i)
         enddo
         s1=eps+0.5d0*(vp*vp+wp*wp)
         do i=1,12
            ddv(i)=gu(i)+vp*gv(i)+wp*gw(i)
         enddo
         do i=1,12
            do j=1,12
               dd=e*a*(ddv(i)*ddv(j)
     &              +s1*(gv(i)*gv(j)+gw(i)*gw(j))
     &              -gu(i)*gu(j))
     &              +e*xip*(0.5d0*(gv(i)*gv(j)+gw(i)*gw(j))
     &              *phip*phip
     &              +ddv(i)*phip*gph(j)+ddv(j)*phip*gph(i)
     &              +s1*gph(i)*gph(j))
               kg(i,j)=kg(i,j)+wg*dd
            enddo
         enddo
      enddo
!
      RETURN
      END
!
!     ---------------------------------------------------------------
      SUBROUTINE cora_fint_u1(xd,x0,vl,n1,a,xi11,xi22,xk,xtors,
     &     e,un,dl0,kloc,fint)
!
      IMPLICIT NONE
!
      INTEGER i,j,k
      REAL*8 xd(2,3),x0(2,3),vl(6,2),n1(3)
      REAL*8 a,xi11,xi22,xk,xtors,e,un,dl0
      REAL*8 kloc(12,12),fint(12)
      REAL*8 proj(12,12),uloc(12),fgeo(12),rloc(12),dd
!
      call cora_projan_u1(xd,x0,vl,n1,uloc,proj)
      call cora_fgeo_u1(uloc,a,xi11,xi22,xk,e,un,dl0,fgeo)
!
      do i=1,12
         dd=0.d0
         do j=1,12
            dd=dd+kloc(i,j)*uloc(j)
         enddo
         rloc(i)=dd+fgeo(i)
      enddo
!
      do i=1,12
         dd=0.d0
         do j=1,12
            dd=dd+proj(j,i)*rloc(j)
         enddo
         fint(i)=dd
      enddo
!
      RETURN
      END
!
!     ---------------------------------------------------------------
!     ---------------------------------------------------------------
!     cora_tangent_u1: exact analytic consistent tangent of the
!     corotational U1 element (no finite differences):
!
!        K = P^T (K_loc + K_g) P + H ,
!        H(a,b) = sum_c r_c d2u_loc_c / dq_a dq_b ,
!        r = K_loc u_loc + f_geo ,
!
!     with K_g the exact Hessian of the geometric energy
!     (cora_kgloc_u1) and H the projector curvature term. The
!     second derivatives of the mean-rotation frame (chord +
!     nbar = exp((th1+th2)/2^) n1) follow from the chain rule
!     (normalization Hessians, cross products, the SO(3)
!     Jacobian derivative cora_djac of cora2d.f); the assembled
!     tangent is verified against finite differences of
!     cora_fint_u1 (agreement 1e-9..1e-7 relative, i.e. FD
!     noise, symmetry to machine precision, rotations up to
!     ~1 rad) and matches the independent symbolic/numeric
!     reference implementation to machine precision.
!
      SUBROUTINE cora_tangent_u1(xd,x0,vl,n1,a,xi11,xi22,xk,xtors,
     &     e,un,dl0,kloc,stiff,lds)
!
      IMPLICIT NONE
!
      INTEGER i,j,k,m,ia,ib,pa,pb,ka,kb,lds
      REAL*8 xd(2,3),x0(2,3),vl(6,2),n1(3)
      REAL*8 a,xi11,xi22,xk,xtors,e,un,dl0
      REAL*8 kloc(12,12),stiff(lds,*)
!
      REAL*8 uloc(12),proj(12,12),fgeo(12),rloc(12),kg(12,12)
      REAL*8 tm0(3,3),tm(3,3),qm(3,3),thb(3),rtb(3,3),nbar(3)
      REAL*8 e1(3),e2(3),dl,dmv,Mv,nbe1
      REAL*8 jlb(3,3),jlt(3,3),ali(3,3),ai(3,3),ni(3,3)
      REAL*8 de(3,3,12),p1(3,12),dnb(3,12),d2nb(3,12,12)
      REAL*8 dma(3,12),dsc1(12),de2v(3,12)
      REAL*8 d2e(3,3,12,12)
      REAL*8 dwin(3,12),dwin2(3,12,12)
      REAL*8 om(3),th(3),dom(3,12),d2om(3,12,12)
      REAL*8 w1(3,3),w2(3,3),w3(3,3),eb(3),dd2
      REAL*8 cd(3),ddv(3),hv(3),hr(3),ca(3),cb(3)
      REAL*8 va(3),vb(3),kap(3),kbp(3),dkap(3),dum(3),dum2(3),dum3(3)
      REAL*8 dd,ha,hb,hsb,d2sc,hmat(12,12),rkl(12,12),
     &  tmp(12,12),hsum
      REAL*8 sgn,sgnb
!
!     local displacements, projector, local force, local Kg
!
      call cora_projan_u1(xd,x0,vl,n1,uloc,proj)
      call cora_fgeo_u1(uloc,a,xi11,xi22,xk,e,un,dl0,fgeo)
      call cora_kgloc_u1(uloc,a,xi11,xi22,e,un,dl0,kg)
      do i=1,12
         dd=0.d0
         do j=1,12
            dd=dd+kloc(i,j)*uloc(j)
         enddo
         rloc(i)=dd+fgeo(i)
         do j=1,12
            rkl(i,j)=kloc(i,j)+kg(i,j)
         enddo
      enddo
!
!     frame
!
      do k=1,3
         thb(k)=0.5d0*(vl(3+k,1)+vl(3+k,2))
         cd(k)=0.5d0*(xd(1,k)+xd(2,k))
      enddo
      call cora_expn(thb,rtb)
      do k=1,3
         nbar(k)=rtb(k,1)*n1(1)+rtb(k,2)*n1(2)+rtb(k,3)*n1(3)
      enddo
      call cora_axes_u1(x0,n1,tm0,dl,dmv)
      call cora_axes_u1(xd,nbar,tm,dl,dmv)
      Mv=dmv
      do k=1,3
         e1(k)=tm(1,k)
         e2(k)=tm(2,k)
      enddo
      nbe1=nbar(1)*e1(1)+nbar(2)*e1(2)+nbar(3)*e1(3)
      call cora_jacob(thb,1.d0,jlb)
      do i=1,3
         do j=1,3
            qm(i,j)=tm(1,i)*tm0(1,j)+tm(2,i)*tm0(2,j)
     &           +tm(3,i)*tm0(3,j)
         enddo
      enddo
!
!     first derivatives of the axes per dof ia = 6*(pa-1)+ka
!
      do i=1,3
         do j=1,12
            p1(i,j)=0.d0
            dnb(i,j)=0.d0
            dma(i,j)=0.d0
            de2v(i,j)=0.d0
         enddo
      enddo
      do ia=1,12
         pa=(ia-1)/6+1
         ka=ia-6*(pa-1)
         if(ka.le.3) then
            if(pa.eq.2) then
               sgn=1.d0
            else
               sgn=-1.d0
            endif
            do m=1,3
               p1(m,ia)=-sgn*e1(m)*e1(ka)/dl
            enddo
            p1(ka,ia)=p1(ka,ia)+sgn/dl
         else
            do m=1,3
               va(m)=0.d0
            enddo
            va(ka-3)=0.5d0
            do m=1,3
               dum(m)=jlb(m,1)*va(1)+jlb(m,2)*va(2)+jlb(m,3)*va(3)
            enddo
            dnb(1,ia)=dum(2)*nbar(3)-dum(3)*nbar(2)
            dnb(2,ia)=dum(3)*nbar(1)-dum(1)*nbar(3)
            dnb(3,ia)=dum(1)*nbar(2)-dum(2)*nbar(1)
         endif
      enddo
      do ia=1,12
         dsc1(ia)=dnb(1,ia)*e1(1)+dnb(2,ia)*e1(2)+dnb(3,ia)*e1(3)
     &        +nbar(1)*p1(1,ia)+nbar(2)*p1(2,ia)+nbar(3)*p1(3,ia)
         do m=1,3
            dma(m,ia)=dnb(m,ia)-dsc1(ia)*e1(m)-nbe1*p1(m,ia)
         enddo
         dd=0.d0
         do m=1,3
            dd=dd+dma(m,ia)*e2(m)
         enddo
         do m=1,3
            de2v(m,ia)=(dma(m,ia)-dd*e2(m))/Mv
            de(1,m,ia)=p1(m,ia)
            de(2,m,ia)=de2v(m,ia)
         enddo
         dum(1)=p1(2,ia)*e2(3)-p1(3,ia)*e2(2)
         dum(2)=p1(3,ia)*e2(1)-p1(1,ia)*e2(3)
         dum(3)=p1(1,ia)*e2(2)-p1(2,ia)*e2(1)
         dum2(1)=e1(2)*de2v(3,ia)-e1(3)*de2v(2,ia)
         dum2(2)=e1(3)*de2v(1,ia)-e1(1)*de2v(3,ia)
         dum2(3)=e1(1)*de2v(2,ia)-e1(2)*de2v(1,ia)
         do m=1,3
            de(3,m,ia)=dum(m)+dum2(m)
         enddo
      enddo
!
!     zero the second derivative arrays (d2e1 is filled for the
!     x-x pairs only, d2nbar for the theta-theta pairs only)
!
      do i=1,3
         do j=1,3
            do ia=1,12
               do ib=1,12
                  d2e(i,j,ia,ib)=0.d0
               enddo
            enddo
         enddo
      enddo
      do i=1,3
         do j=1,12
            do ia=1,12
               d2nb(i,j,ia)=0.d0
            enddo
         enddo
      enddo
!
!     second derivatives of nbar (theta-theta)
!
      do ia=1,12
         pa=(ia-1)/6+1
         ka=ia-6*(pa-1)
         if(ka.le.3) goto 100
         do ib=1,12
            pb=(ib-1)/6+1
            kb=ib-6*(pb-1)
            if(kb.le.3) goto 110
            do m=1,3
               va(m)=0.d0
               vb(m)=0.d0
            enddo
            va(ka-3)=0.5d0
            vb(kb-3)=0.5d0
            do m=1,3
               kap(m)=jlb(m,1)*va(1)+jlb(m,2)*va(2)+jlb(m,3)*va(3)
               kbp(m)=jlb(m,1)*vb(1)+jlb(m,2)*vb(2)+jlb(m,3)*vb(3)
            enddo
            call cora_djac(thb,vb,1.d0,w1)
            do m=1,3
               dkap(m)=w1(m,1)*va(1)+w1(m,2)*va(2)+w1(m,3)*va(3)
            enddo
!     d2nbar = dKa x nbar + Ka x (Kb x nbar)
            dum(1)=dkap(2)*nbar(3)-dkap(3)*nbar(2)
            dum(2)=dkap(3)*nbar(1)-dkap(1)*nbar(3)
            dum(3)=dkap(1)*nbar(2)-dkap(2)*nbar(1)
            dum2(1)=kbp(2)*nbar(3)-kbp(3)*nbar(2)
            dum2(2)=kbp(3)*nbar(1)-kbp(1)*nbar(3)
            dum2(3)=kbp(1)*nbar(2)-kbp(2)*nbar(1)
            dum3(1)=kap(2)*dum2(3)-kap(3)*dum2(2)
            dum3(2)=kap(3)*dum2(1)-kap(1)*dum2(3)
            dum3(3)=kap(1)*dum2(2)-kap(2)*dum2(1)
            do m=1,3
               d2nb(m,ia,ib)=dum(m)+dum3(m)
            enddo
 110        continue
         enddo
 100     continue
      enddo
!
!     second derivatives of e1 (x-x)
!
      do ia=1,12
         pa=(ia-1)/6+1
         ka=ia-6*(pa-1)
         if(ka.gt.3) goto 200
         if(pa.eq.2) then
            sgn=1.d0
         else
            sgn=-1.d0
         endif
         do ib=1,12
            pb=(ib-1)/6+1
            kb=ib-6*(pb-1)
            if(kb.gt.3) goto 210
            if(pb.eq.2) then
               sgnb=1.d0
            else
               sgnb=-1.d0
            endif
            do m=1,3
               d2e(1,m,ia,ib)=-(p1(m,ib)*(e1(ka)*sgn)
     &              +e1(m)*(p1(ka,ib)*sgn)
     &              +p1(m,ia)*(e1(kb)*sgnb))/dl
            enddo
 210        continue
         enddo
 200     continue
      enddo
!
!     second derivatives of e2 (all dof pairs)
!
      do ia=1,12
         do ib=1,12
!     d2(nbar.e1)
            d2sc=d2nb(1,ia,ib)*e1(1)+d2nb(2,ia,ib)*e1(2)
     &           +d2nb(3,ia,ib)*e1(3)
            do m=1,3
               d2sc=d2sc+dnb(m,ia)*p1(m,ib)+dnb(m,ib)*p1(m,ia)
     &              +nbar(m)*d2e(1,m,ia,ib)
            enddo
!     d2m
            do m=1,3
               dum(m)=d2nb(m,ia,ib)-d2sc*e1(m)-dsc1(ia)*p1(m,ib)
     &              -dsc1(ib)*p1(m,ia)
            enddo
!     hs_a = e2.dm_a, hb = de2_b.dm_a, hs_b = e2.dm_b, h2 = e2.d2m
            ha=0.d0
            hb=0.d0
            hsb=0.d0
            dd=0.d0
            do m=1,3
               ha=ha+e2(m)*dma(m,ia)
               hb=hb+de2v(m,ib)*dma(m,ia)
               hsb=hsb+e2(m)*dma(m,ib)
               dd=dd+e2(m)*dum(m)
            enddo
            do m=1,3
               dum2(m)=(dum(m)-dd*e2(m))/Mv
     &              -(de2v(m,ib)*ha+e2(m)*hb+hsb*de2v(m,ia))/Mv
               d2e(2,m,ia,ib)=dum2(m)
            enddo
         enddo
      enddo
!
!     second derivatives of e3
!
      do ia=1,12
         do ib=1,12
            dum(1)=d2e(1,2,ia,ib)*e2(3)-d2e(1,3,ia,ib)*e2(2)
            dum(2)=d2e(1,3,ia,ib)*e2(1)-d2e(1,1,ia,ib)*e2(3)
            dum(3)=d2e(1,1,ia,ib)*e2(2)-d2e(1,2,ia,ib)*e2(1)
            dum2(1)=p1(2,ia)*de2v(3,ib)-p1(3,ia)*de2v(2,ib)
            dum2(2)=p1(3,ia)*de2v(1,ib)-p1(1,ia)*de2v(3,ib)
            dum2(3)=p1(1,ia)*de2v(2,ib)-p1(2,ia)*de2v(1,ib)
            dum3(1)=p1(2,ib)*de2v(3,ia)-p1(3,ib)*de2v(2,ia)
            dum3(2)=p1(3,ib)*de2v(1,ia)-p1(1,ib)*de2v(3,ia)
            dum3(3)=p1(1,ib)*de2v(2,ia)-p1(2,ib)*de2v(1,ia)
            ca(1)=e1(2)*d2e(2,3,ia,ib)-e1(3)*d2e(2,2,ia,ib)
            ca(2)=e1(3)*d2e(2,1,ia,ib)-e1(1)*d2e(2,3,ia,ib)
            ca(3)=e1(1)*d2e(2,2,ia,ib)-e1(2)*d2e(2,1,ia,ib)
            do m=1,3
               d2e(3,m,ia,ib)=dum(m)+dum2(m)+dum3(m)+ca(m)
            enddo
         enddo
      enddo
!
!     frame rotation increments dw_a = vee(W_a),
!     W(i,k) = sum_m de(m,i,a) tm(m,k)
!
      do ia=1,12
         do i=1,3
            do k=1,3
               dd=0.d0
               do m=1,3
                  dd=dd+de(m,i,ia)*tm(m,k)
               enddo
               w1(i,k)=dd
            enddo
         enddo
         dwin(1,ia)=0.5d0*(w1(3,2)-w1(2,3))
         dwin(2,ia)=0.5d0*(w1(1,3)-w1(3,1))
         dwin(3,ia)=0.5d0*(w1(2,1)-w1(1,2))
      enddo
!
!     d2W(a,b)(i,k) = sum_m d2e(m,i,a,b) tm(m,k)
!                   + sum_m de(m,i,a) de(m,k,b)
!
      do ia=1,12
         do ib=1,12
            do i=1,3
               do k=1,3
                  dd=0.d0
                  do m=1,3
                     dd=dd+d2e(m,i,ia,ib)*tm(m,k)
     &                    +de(m,i,ia)*de(m,k,ib)
                  enddo
                  w1(i,k)=dd
               enddo
            enddo
            dwin2(1,ia,ib)=0.5d0*(w1(3,2)-w1(2,3))
            dwin2(2,ia,ib)=0.5d0*(w1(1,3)-w1(3,1))
            dwin2(3,ia,ib)=0.5d0*(w1(2,1)-w1(1,2))
         enddo
      enddo
!
!     H assembly
!
      do i=1,12
         do j=1,12
            hmat(i,j)=0.d0
         enddo
      enddo
      do i=1,2
         do k=1,3
            th(k)=vl(3+k,i)
            ddv(k)=xd(i,k)-cd(k)
         enddo
         call cora_om(th,qm,om)
         call cora_jacob(om,1.d0,jlt)
         call cora_inv3(jlt,ali)
         call cora_jacob(om,-1.d0,jlt)
         call cora_inv3(jlt,ai)
         call cora_jacob(th,1.d0,jlt)
         do k=1,3
            do m=1,3
               dd=0.d0
               do j=1,3
                  dd=dd+ali(k,j)*jlt(j,m)
               enddo
               ni(k,m)=dd
            enddo
         enddo
!     dom(:,a) = -ai dw_a (+ ni column for the own rotations)
         do ia=1,12
            do k=1,3
               dd=0.d0
               do m=1,3
                  dd=dd-ai(k,m)*dwin(m,ia)
               enddo
               dom(k,ia)=dd
            enddo
            pa=(ia-1)/6+1
            ka=ia-6*(pa-1)
            if(ka.gt.3.and.pa.eq.i) then
               do k=1,3
                  dom(k,ia)=dom(k,ia)+ni(k,ka-3)
               enddo
            endif
         enddo
!     d2om(:,a,b)
         do ia=1,12
            pa=(ia-1)/6+1
            ka=ia-6*(pa-1)
            do ib=1,12
               pb=(ib-1)/6+1
               kb=ib-6*(pb-1)
!     w2 = ai (dJr(om).dom_b) ai
               call cora_djac(om,dom(1,ib),-1.d0,w1)
               do k=1,3
                  do m=1,3
                     dd=0.d0
                     do j=1,3
                        dd=dd+ai(k,j)*w1(j,m)
                     enddo
                     w2(k,m)=dd
                  enddo
               enddo
               do k=1,3
                  dd=0.d0
                  dd2=0.d0
                  do m=1,3
                     dum(m)=0.d0
                     do j=1,3
                        dum(m)=dum(m)+w2(k,j)*ai(j,m)
                     enddo
                     dd=dd+dum(m)*dwin(m,ia)
                     dd2=dd2-ai(k,m)*dwin2(m,ia,ib)
                  enddo
                  d2om(k,ia,ib)=dd+dd2
               enddo
               if(ka.gt.3.and.pa.eq.i) then
!     f = -ali (dJl(om).dom_b) ni_col(ka)  [+ direct-direct]
                  call cora_djac(om,dom(1,ib),1.d0,w1)
                  do k=1,3
                     dum(k)=0.d0
                     do m=1,3
                        dum(k)=dum(k)+w1(k,m)*ni(m,ka-3)
                     enddo
                  enddo
                  if(kb.gt.3.and.pb.eq.i) then
                     do m=1,3
                        eb(m)=0.d0
                     enddo
                     eb(kb-3)=1.d0
                     call cora_djac(th,eb,1.d0,w3)
                     do k=1,3
                        dum(k)=dum(k)-w3(k,ka-3)
                     enddo
                  endif
                  do k=1,3
                     dd=0.d0
                     do m=1,3
                        dd=dd-ali(k,m)*dum(m)
                     enddo
                     d2om(k,ia,ib)=d2om(k,ia,ib)+dd
                  enddo
               endif
            enddo
         enddo
!     accumulate H(a,b)
!
         do ia=1,12
            pa=(ia-1)/6+1
            ka=ia-6*(pa-1)
            do ib=1,12
               pb=(ib-1)/6+1
               kb=ib-6*(pb-1)
!     translation rows: d2e ddv + de(a) dddv/db + de(b) dddv/da
               do k=1,3
                  dd=0.d0
                  do m=1,3
                     dd=dd+d2e(k,m,ia,ib)*ddv(m)
                  enddo
                  hv(k)=dd
               enddo
               if(kb.le.3) then
                  sgnb=1.d0
                  if(pb.ne.i) sgnb=0.d0
                  do k=1,3
                     hv(k)=hv(k)+de(k,kb,ia)*(sgnb-0.5d0)
                  enddo
               endif
               if(ka.le.3) then
                  sgnb=1.d0
                  if(pa.ne.i) sgnb=0.d0
                  do k=1,3
                     hv(k)=hv(k)+de(k,ka,ib)*(sgnb-0.5d0)
                  enddo
               endif
               hsum=0.d0
               do k=1,3
                  hsum=hsum+rloc(6*(i-1)+k)*hv(k)
               enddo
!     rotation rows: d2e om + de(a) dom(b) + de(b) dom(a) + tm d2om
               do k=1,3
                  dd=0.d0
                  do m=1,3
                     dd=dd+d2e(k,m,ia,ib)*om(m)
     &                    +de(k,m,ia)*dom(m,ib)
     &                    +de(k,m,ib)*dom(m,ia)
     &                    +tm(k,m)*d2om(m,ia,ib)
                  enddo
                  hr(k)=dd
               enddo
               do k=1,3
                  hsum=hsum+rloc(6*(i-1)+3+k)*hr(k)
               enddo
               hmat(ia,ib)=hmat(ia,ib)+hsum
            enddo
         enddo
      enddo
!
!     stiff = P^T (Kloc + Kg) P + sym(H)
!
      do i=1,12
         do j=1,12
            dd=0.d0
            do m=1,12
               dd=dd+rkl(i,m)*proj(m,j)
            enddo
            tmp(i,j)=dd
         enddo
      enddo
      do i=1,12
         do j=1,12
            dd=0.d0
            do m=1,12
               dd=dd+proj(m,i)*tmp(m,j)
            enddo
            stiff(i,j)=dd+0.5d0*(hmat(i,j)+hmat(j,i))
         enddo
      enddo
!
      RETURN
      END
!
