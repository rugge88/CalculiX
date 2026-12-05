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
      subroutine e_c3d_u1ghostf(co,kon,indexe,lakon,nelem,xl,dl,e1,a,
     &     e,un,v,fn,mi)
!
!     internal (nodal) forces of the ghost part of the u1 user
!     element with 10 nodes: contributions of the ghost brick and
!     of the penalty tie to fn, needed for the residual in
!     nonlinear calculations (e.g. contact)
!
      implicit none
!
      character*8 lakon(*)
!
      integer kon(*),indexe,nelem,mi(*),i,j,k,ib,nope,bc,
     &     kgnode(8),node
!
      real*8 co(3,*),xl(3,2),e1(3),a,e,un,dl,v(0:mi(2),*),
     &     fn(0:mi(2),*),ktie,eg,r(3),pb(3),pp,bmat(3,12),
     &     kg(24,24),xg(3,8),ub(12),ug(24),w(3),val
!
      nope=ichar(lakon(nelem)(8:8))
      if(nope.ne.10) return
!
!     ghost nodes and their coordinates
!
      do i=1,8
         kgnode(i)=kon(indexe+2+i)
         do j=1,3
            xg(j,i)=co(j,kgnode(i))
         enddo
      enddo
!
      ktie=1.d4*e*a/dl
      eg=1.d-6*e
!
      call e_c3d_u1brick(xg,eg,un,kg)
!
!     element dofs: beam (translations and rotations) and ghost
!     translations
!
      do j=1,6
         ub(j)=v(j,kon(indexe+1))
         ub(j+6)=v(j,kon(indexe+2))
      enddo
      do i=1,8
         do j=1,3
            ug(3*i-3+j)=v(j,kgnode(i))
         enddo
      enddo
!
      do i=1,8
!
!        beam node the ghost node belongs to
!
         pp=(xg(1,i)-xl(1,1))*e1(1)
     &        +(xg(2,i)-xl(2,1))*e1(2)
     &        +(xg(3,i)-xl(3,1))*e1(3)
         if(pp.lt.0.5d0*dl) then
            ib=1
         else
            ib=2
         endif
         do j=1,3
            pb(j)=xl(j,ib)
            r(j)=xg(j,i)-pb(j)
         enddo
         do j=1,3
            do k=1,12
               bmat(j,k)=0.d0
            enddo
         enddo
         bc=6*(ib-1)
         bmat(1,bc+1)=1.d0
         bmat(1,bc+5)=r(3)
         bmat(1,bc+6)=-r(2)
         bmat(2,bc+2)=1.d0
         bmat(2,bc+6)=r(1)
         bmat(2,bc+4)=-r(3)
         bmat(3,bc+3)=1.d0
         bmat(3,bc+4)=r(2)
         bmat(3,bc+5)=-r(1)
!
!        tie stretch: w = u_ghost - b u_beam
!
         do j=1,3
            w(j)=ug(3*i-3+j)
            do k=1,12
               w(j)=w(j)-bmat(j,k)*ub(k)
            enddo
         enddo
!
!        internal force on the ghost translations:
!        brick + tie
!
         do j=1,3
            val=0.d0
            do k=1,24
               val=val+kg(3*i-3+j,k)*ug(k)
            enddo
            fn(j,kgnode(i))=fn(j,kgnode(i))+val+ktie*w(j)
         enddo
!
!        internal force on the beam dofs: tie reaction
!
         do k=1,6
            val=0.d0
            do j=1,3
               val=val-ktie*bmat(j,bc+k)*w(j)
            enddo
            node=kon(indexe+ib)
            fn(k,node)=fn(k,node)+val
         enddo
      enddo
!
      return
      end
