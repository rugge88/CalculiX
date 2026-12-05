!
!     CalculiX - A 3-dimensional finite element program
!     Copyright (C) 1998-2015 Guido Dhondt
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
      subroutine e_c3d_u1beamf(co,kon,indexe,xl,dl,e1,e2,e3,a,e,un,
     &     xi11,xi22,xk,v,fn,mi)
!
!     consistent internal nodal forces of the u1 timoshenko beam:
!     fn = t^t k_loc t u, with k_loc the closed-form element
!     stiffness of e_c3d_u1. needed for the residual in nonlinear
!     iterations (e.g. contact), where the stress-based fn of
!     resultsmech_u1 is not consistent with the element stiffness
!
      implicit none
!
      integer kon(*),indexe,mi(*),i,j,k,node1,node2
!
      real*8 co(3,*),xl(3,2),e1(3),e2(3),e3(3),a,e,un,dl,
     &     xi11,xi22,xk,v(0:mi(2),*),fn(0:mi(2),*),
     &     um,y1,y2,y3,z1,z2,z3,kl(12,12),tmg(12,12),tm(3,3),
     &     ug(12),ul(12),fl(12),fg(12),val
!
      um=e/(1.d0+un)
      um=um/2.d0
!
!     closed-form local stiffness (appendix a of the article by
!     yunhua luo), identical to e_c3d_u1
!
      do i=1,12
         do j=1,12
            kl(i,j)=0.d0
            tmg(i,j)=0.d0
         enddo
      enddo
!
      y1=xk*um*a*e*xi11*(12.d0*e*xi11+xk*um*a*dl*dl)
      y2=(12.d0*e*xi11-xk*um*a*dl*dl)**2
      y3=4.d0*e*xi11*((xk*um*a)**2*dl**4
     &     +3.d0*xk*um*a*dl*dl*e*xi11+36.d0*(e*xi11)**2)
      z1=xk*um*a*e*xi22*(12.d0*e*xi22+xk*um*a*dl*dl)
      z2=(12.d0*e*xi22-xk*um*a*dl*dl)**2
      z3=4.d0*e*xi22*((xk*um*a)**2*dl**4
     &     +3.d0*xk*um*a*dl*dl*e*xi22+36.d0*(e*xi22)**2)
!
      kl(1,1)=e*a/dl
      kl(1,7)=-kl(1,1)
      kl(2,2)=12.d0*y1/(dl*y2)
      kl(2,6)=6.d0*y1/y2
      kl(2,8)=-kl(2,2)
      kl(2,12)=kl(2,6)
      kl(3,3)=12.d0*z1/(dl*z2)
      kl(3,5)=-6.d0*z1/z2
      kl(3,9)=-kl(3,3)
      kl(3,11)=kl(3,5)
      kl(4,4)=um*(xi11+xi22)/dl
      kl(4,10)=-kl(4,4)
      kl(5,5)=z3/(dl*z2)
      kl(5,9)=6.d0*z1/z2
      kl(5,11)=-2.d0*e*xi22*(72.d0*(e*xi22)**2
     &     -(xk*um*a)**2*dl**4-30.d0*xk*um*a*dl*dl*e*xi22)/(dl*z2)
      kl(6,6)=y3/(dl*y2)
      kl(6,8)=-6.d0*y1/y2
      kl(6,12)=-2.d0*e*xi11*(-(xk*um*a)**2*dl**4
     &     -30.d0*xk*um*a*dl*dl*e*xi11+72.d0*(e*xi11)**2)/(dl*y2)
      kl(7,7)=kl(1,1)
      kl(8,8)=12.d0*y1/(dl*y2)
      kl(8,12)=-6.d0*y1/y2
      kl(9,9)=12.d0*z1/(dl*z2)
      kl(9,11)=6.d0*z1/z2
      kl(10,10)=kl(4,4)
      kl(11,11)=z3/(dl*z2)
      kl(12,12)=y3/(dl*y2)
!
      do i=1,12
         do j=1,12
            if(j.lt.i) kl(i,j)=kl(j,i)
         enddo
      enddo
!
!     transformation local <-> global
!
      do j=1,3
         tm(1,j)=e1(j)
         tm(2,j)=e2(j)
         tm(3,j)=e3(j)
      enddo
      do i=1,4
         do j=1,3
            do k=1,3
               tmg(3*(i-1)+j,3*(i-1)+k)=tm(j,k)
            enddo
         enddo
      enddo
!
!     current global dofs of the element
!
      node1=kon(indexe+1)
      node2=kon(indexe+2)
      do i=1,6
         ug(i)=v(i,node1)
         ug(i+6)=v(i,node2)
      enddo
!
!     u_loc = t u_glob ; f_loc = k u_loc ; f_glob = t^t f_loc
!
      do i=1,12
         val=0.d0
         do k=1,12
            val=val+tmg(i,k)*ug(k)
         enddo
         ul(i)=val
      enddo
      do i=1,12
         val=0.d0
         do k=1,12
            val=val+kl(i,k)*ul(k)
         enddo
         fl(i)=val
      enddo
      do i=1,12
         val=0.d0
         do k=1,12
            val=val+tmg(k,i)*fl(k)
         enddo
         fg(i)=val
      enddo
!
      do i=1,6
         fn(i,node1)=fn(i,node1)+fg(i)
         fn(i,node2)=fn(i,node2)+fg(i+6)
      enddo
!
      return
      end
