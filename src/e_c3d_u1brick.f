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
      subroutine e_c3d_u1brick(xg,eg,un,kg)
!
!     linear elastic stiffness of an 8-node hexahedron with the
!     node ordering of the ghost skin of the u1 user element
!
      implicit none
!
      integer i,j,k,l,ig,jg
!
      real*8 xg(3,8),eg,un,kg(24,24),rmu,rlam,dm(6,6),
     &     shp(3,8),b(6,24),dd(6,24),xj(3,3),xji(3,3),
     &     detj,gc(2),xq(3,8),xi1,xi2,xi3,dn(3,8),val
!
      data xq/-1.d0,-1.d0,-1.d0, 1.d0,-1.d0,-1.d0, 1.d0, 1.d0,-1.d0,
     &     -1.d0, 1.d0,-1.d0, -1.d0,-1.d0, 1.d0, 1.d0,-1.d0, 1.d0,
     &     1.d0, 1.d0, 1.d0, -1.d0, 1.d0, 1.d0/
      data gc/-0.577350269189626d0, 0.577350269189626d0/
!
      rmu=eg/(2.d0*(1.d0+un))
      rlam=eg*un/((1.d0+un)*(1.d0-2.d0*un))
!
      do i=1,24
         do j=1,24
            kg(i,j)=0.d0
         enddo
      enddo
!
      do i=1,6
         do j=1,6
            dm(i,j)=0.d0
         enddo
      enddo
      dm(1,1)=rlam+2.d0*rmu
      dm(2,2)=rlam+2.d0*rmu
      dm(3,3)=rlam+2.d0*rmu
      dm(1,2)=rlam
      dm(1,3)=rlam
      dm(2,3)=rlam
      dm(2,1)=rlam
      dm(3,1)=rlam
      dm(3,2)=rlam
      dm(4,4)=rmu
      dm(5,5)=rmu
      dm(6,6)=rmu
!
      do ig=1,2
         xi1=gc(ig)
         do jg=1,2
            xi2=gc(jg)
            do l=1,2
               xi3=gc(l)
!
!              natural derivatives of the shape functions
!
               do i=1,8
                  dn(1,i)=xq(1,i)*(1.d0+xq(2,i)*xi2)
     &                 *(1.d0+xq(3,i)*xi3)/8.d0
                  dn(2,i)=xq(2,i)*(1.d0+xq(1,i)*xi1)
     &                 *(1.d0+xq(3,i)*xi3)/8.d0
                  dn(3,i)=xq(3,i)*(1.d0+xq(1,i)*xi1)
     &                 *(1.d0+xq(2,i)*xi2)/8.d0
               enddo
!
!              jacobian
!
               do i=1,3
                  do j=1,3
                     xj(i,j)=0.d0
                     do k=1,8
                        xj(i,j)=xj(i,j)+dn(i,k)*xg(j,k)
                     enddo
                  enddo
               enddo
               detj=xj(1,1)*(xj(2,2)*xj(3,3)-xj(2,3)*xj(3,2))
     &              -xj(1,2)*(xj(2,1)*xj(3,3)-xj(2,3)*xj(3,1))
     &              +xj(1,3)*(xj(2,1)*xj(3,2)-xj(2,2)*xj(3,1))
               if(dabs(detj).lt.1.d-24) then
                  write(*,*) '*ERROR in e_c3d_u1brick: degenerate'
                  write(*,*) '       ghost brick in the user element'
                  call exit(201)
               endif
!
!              inverse jacobian
!
               xji(1,1)=(xj(2,2)*xj(3,3)-xj(2,3)*xj(3,2))/detj
               xji(1,2)=(xj(1,3)*xj(3,2)-xj(1,2)*xj(3,3))/detj
               xji(1,3)=(xj(1,2)*xj(2,3)-xj(1,3)*xj(2,2))/detj
               xji(2,1)=(xj(2,3)*xj(3,1)-xj(2,1)*xj(3,3))/detj
               xji(2,2)=(xj(1,1)*xj(3,3)-xj(1,3)*xj(3,1))/detj
               xji(2,3)=(xj(1,3)*xj(2,1)-xj(1,1)*xj(2,3))/detj
               xji(3,1)=(xj(2,1)*xj(3,2)-xj(2,2)*xj(3,1))/detj
               xji(3,2)=(xj(1,2)*xj(3,1)-xj(1,1)*xj(3,2))/detj
               xji(3,3)=(xj(1,1)*xj(2,2)-xj(1,2)*xj(2,1))/detj
!
!              b matrix (engineering shear)
!
               do i=1,6
                  do j=1,24
                     b(i,j)=0.d0
                  enddo
               enddo
               do i=1,8
                  do j=1,3
                     shp(j,i)=0.d0
                     do k=1,3
                        shp(j,i)=shp(j,i)+xji(j,k)*dn(k,i)
                     enddo
                  enddo
                  b(1,3*i-2)=shp(1,i)
                  b(2,3*i-1)=shp(2,i)
                  b(3,3*i)=shp(3,i)
                  b(4,3*i-2)=shp(2,i)
                  b(4,3*i-1)=shp(1,i)
                  b(5,3*i-2)=shp(3,i)
                  b(5,3*i)=shp(1,i)
                  b(6,3*i-1)=shp(3,i)
                  b(6,3*i)=shp(2,i)
               enddo
!
!              dd = dm . b
!
               do i=1,6
                  do j=1,24
                     dd(i,j)=0.d0
                     do k=1,6
                        dd(i,j)=dd(i,j)+dm(i,k)*b(k,j)
                     enddo
                  enddo
               enddo
!
               do i=1,24
                  do j=1,24
                     val=0.d0
                     do k=1,6
                        val=val+b(k,i)*dd(k,j)
                     enddo
                     kg(i,j)=kg(i,j)+val*dabs(detj)
                  enddo
               enddo
!
            enddo
         enddo
      enddo
!
      return
      end
