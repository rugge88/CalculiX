!
!     CalculiX - A 3-dimensional finite element program
!              Copyright (C) 1998-2015 Guido Dhondt
!
!     This program is free software; you can redistribute it and/or
!     modify it under the terms of the GNU General Public License as
!     published by the Free Software Foundation(version 2);
!     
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
      subroutine extrapolate_u(yi,yn,ipkon,inum,kon,lakon,nfield,nk,
     &  ne,mi,ndim,orab,ielorien,co,iorienloc,cflag,
     &  vold,iforce,ielmat,thicke,ielprop,prop,i)
!
!     extrapolates nfield values at the integration points to the 
!     nodes for user element i
!
      implicit none
!
      character*1 cflag
      character*8 lakon(*)
!
      integer ipkon(*),inum(*),kon(*),mi(*),ne,nfield,nk,i,ndim,
     &  iorienloc,ielorien(mi(3),*),ielmat(mi(3),*),ielprop(*),iforce
!
      real*8 yi(ndim,mi(1),*),yn(nfield,*),orab(7,*),co(3,*),prop(*),
     &  vold(0:mi(2),*),thicke(mi(3),*)
!
      if(lakon(i)(2:3).eq.'1 ') then
         call extrapolate_u1(yi,yn,ipkon,inum,kon,lakon,nfield,nk,
     &        ne,mi,ndim,orab,ielorien,co,iorienloc,cflag,
     &        vold,iforce,ielmat,thicke,ielprop,prop,i)
      elseif(lakon(i)(2:3).eq.'S3') then
         call extrapolate_us3(yi,yn,ipkon,inum,kon,lakon,nfield,nk,
     &        ne,mi,ndim,orab,ielorien,co,iorienloc,cflag,
     &        vold,iforce,ielmat,thicke,ielprop,prop,i)
      elseif((lakon(i)(2:4).eq.'S45').or.
     &        (lakon(i)(2:3).eq.'M4').or.
     &        (lakon(i)(2:3).eq.'M5')) then
         call extrapolate_us45(yi,yn,ipkon,inum,kon,lakon,nfield,nk,
     &        ne,mi,ndim,orab,ielorien,co,iorienloc,cflag,
     &        vold,iforce,ielmat,thicke,ielprop,prop,i)
      elseif((lakon(i)(2:3).eq.'M6').or.
     &        (lakon(i)(2:3).eq.'M7')) then
         call extrapolate_um67(yi,yn,ipkon,inum,kon,lakon,nfield,nk,
     &        ne,mi,ndim,orab,ielorien,co,iorienloc,cflag,
     &        vold,iforce,ielmat,thicke,ielprop,prop,i)
      endif
!
      return
      end
!
      subroutine extrapolate_um67(yi,yn,ipkon,inum,kon,lakon,nfield,nk,
     &  ne,mi,ndim,orab,ielorien,co,iorienloc,cflag,
     &  vold,iforce,ielmat,thicke,ielprop,prop,i)
!
!     extrapolates the integration point values of the 8-node hex
!     user elements UM6/UM7 to the 8 corner nodes. The 20 integration
!     points are ordered ll=(kgp-1)*5+it with kgp=(ii-1)*2+jj (2x2
!     in-plane Gauss points) and it=1..5 the through-thickness points
!     zeta=tl(it). The 5 layers of each in-plane point are collapsed
!     to the bottom/top faces by a linear fit in zeta (exact for
!     fields linear in zeta), then each face's 2x2 Gauss values are
!     extrapolated bilinearly to its 4 corner nodes with the standard
!     ccx coefficients 1/4*(1+sqrt(3)*r)*(1+sqrt(3)*s), limited to
!     the min/max of that face's Gauss values.
!
      implicit none
!
      character*1 cflag
      character*8 lakon(*)
!
      integer ipkon(*),inum(*),kon(*),mi(*),ne,nfield,nk,i,ndim,
     &  iorienloc,ielorien(mi(3),*),ielmat(mi(3),*),ielprop(*),iforce
!
      real*8 yi(ndim,mi(1),*),yn(nfield,*),orab(7,*),co(3,*),prop(*),
     &  vold(0:mi(2),*),thicke(mi(3),*)
!
      integer indexe,j,k,it,ll,kgp,ii,jj,node
      integer rn(4),sn(4),dx(2),dy(2)
      real*8 rt3,zt(5),vbot(4),vtop(4),vmin,vmax,dd,aa,bb,snn,szz
      data zt /-1.d0,-0.5d0,0.d0,0.5d0,1.d0/
      data rn /-1,1,1,-1/
      data sn /-1,-1,1,1/
      data dx /-1,1/
      data dy /-1,1/
!
      rt3=dsqrt(3.d0)
      if(iorienloc.ne.0) then
         write(*,*) '*ERROR in extrapolate_um67'
         write(*,*) '       no local orientation for variables'
         write(*,*) '       belonging to this type of element'
         write(*,*) '       allowed'
         call exit(201)
      endif
      indexe=ipkon(i)
      do j=1,8
         node=kon(indexe+j)
         inum(node)=inum(node)+1
      enddo
      do k=1,nfield
!
!     collapse the 5 through-thickness layers of each in-plane point
!     to the bottom (zeta=-1) and top (zeta=+1) faces
!
         do kgp=1,4
            snn=0.d0
            szz=0.d0
            do it=1,5
               ll=(kgp-1)*5+it
               snn=snn+yi(k,ll,i)
               szz=szz+zt(it)*yi(k,ll,i)
            enddo
            aa=snn/5.d0
            bb=szz/2.5d0
            vbot(kgp)=aa-bb
            vtop(kgp)=aa+bb
         enddo
!
!     bilinear extrapolation of each face to its 4 corner nodes
!     (nodes 1..4 bottom, 5..8 top), clamped to the face Gauss range
!
         do j=1,4
            vmin=min(vbot(1),vbot(2),vbot(3),vbot(4))
            vmax=max(vbot(1),vbot(2),vbot(3),vbot(4))
            dd=0.d0
            do kgp=1,4
               ii=(kgp-1)/2+1
               jj=kgp-2*(ii-1)
               dd=dd+0.25d0*(1.d0+rt3*rn(j)*dx(ii))
     &              *(1.d0+rt3*sn(j)*dy(jj))*vbot(kgp)
            enddo
            node=kon(indexe+j)
            yn(k,node)=yn(k,node)+min(max(dd,vmin),vmax)
            vmin=min(vtop(1),vtop(2),vtop(3),vtop(4))
            vmax=max(vtop(1),vtop(2),vtop(3),vtop(4))
            dd=0.d0
            do kgp=1,4
               ii=(kgp-1)/2+1
               jj=kgp-2*(ii-1)
               dd=dd+0.25d0*(1.d0+rt3*rn(j)*dx(ii))
     &              *(1.d0+rt3*sn(j)*dy(jj))*vtop(kgp)
            enddo
            node=kon(indexe+j+4)
            yn(k,node)=yn(k,node)+min(max(dd,vmin),vmax)
         enddo
      enddo
!
      return
      end
