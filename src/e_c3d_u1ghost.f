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
      subroutine e_c3d_u1ghost(co,kon,indexe,lakonl,xl,dl,e1,a,e,un,
     &     s,sm,stiffness,mass)
!
!     ghost part of the user element u1 when declared with 10 nodes:
!     nodes 1,2 are the beam nodes, nodes 3..10 form an immersed
!     c3d8 brick which is mechanically soft. the translational dofs
!     of the brick are tied to the rigid-section kinematics of the
!     beam by a penalty stiffness, so that the brick can be used as
!     a slave surface for contact while adding (nearly) no stiffness
!     to the beam
!
      implicit none
!
      character*8 lakonl
!
      integer kon(*),indexe,stiffness,mass,i,j,k,m,ib,nope,
     &     idof,jdof,bc,kgnode(8)
!
      real*8 co(3,*),xl(3,2),e1(3),a,e,un,dl,s(60,60),sm(60,60),
     &     ktie,eps,eg,r(3),pb(3),pp,bmat(3,12),kg(24,24),
     &     xg(3,8),val
!
      nope=ichar(lakonl(8:8))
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
!     penalty stiffnesses
!
      ktie=1.d4*e*a/dl
      eps=1.d-2*e*a/dl
!
!     soft isotropic ghost material
!
      eg=1.d-6*e
!
!     ghost brick stiffness
!
      if(stiffness.eq.1) then
!
         call e_c3d_u1brick(xg,eg,un,kg)
!
!        assemble brick stiffness into s (upper and lower triangle)
!
         do i=1,8
            do k=1,3
               do j=i,8
                  do m=1,3
                     if(j.eq.i.and.m.lt.k) cycle
                     idof=6*(i+1)+k
                     jdof=6*(j+1)+m
                     val=kg(3*i-3+k,3*j-3+m)
                     if(idof.le.jdof) then
                        s(idof,jdof)=s(idof,jdof)+val
                     else
                        s(jdof,idof)=s(jdof,idof)+val
                     endif
                  enddo
               enddo
            enddo
         enddo
!
!        penalty tie of the ghost nodes to the beam rigid-section
!        kinematics: u_p = u_beam + theta x r
!
         do i=1,8
!
!           beam node the ghost node belongs to
!
            pp=(xg(1,i)-xl(1,1))*e1(1)
     &           +(xg(2,i)-xl(2,1))*e1(2)
     &           +(xg(3,i)-xl(3,1))*e1(3)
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
!           diagonal terms on the ghost translations
!
            do k=1,3
               idof=6*(i+1)+k
               s(idof,idof)=s(idof,idof)+ktie
            enddo
!
!           coupling terms ghost translations - beam dofs
!
            do k=1,3
               idof=6*(i+1)+k
               do j=1,12
                  val=-ktie*bmat(k,j)
                  if(idof.le.j) then
                     s(idof,j)=s(idof,j)+val
                  else
                     s(j,idof)=s(j,idof)+val
                  endif
               enddo
            enddo
!
!           beam dofs - beam dofs contribution
!
            do j=1,12
               do k=j,12
                  val=0.d0
                  do m=1,3
                     val=val+ktie*bmat(m,j)*bmat(m,k)
                  enddo
                  s(j,k)=s(j,k)+val
               enddo
            enddo
!
!           small diagonal on the ghost rotations (otherwise
!           singular dofs)
!
            do k=4,6
               idof=6*(i+1)+k
               s(idof,idof)=s(idof,idof)+eps
            enddo
         enddo
      endif
!
!     small diagonal on the ghost dofs of the mass matrix
!
      if(mass.eq.1) then
         do i=1,8
            do k=1,6
               idof=6*(i+1)+k
               sm(idof,idof)=sm(idof,idof)+eps
            enddo
         enddo
      endif
!
      return
      end
