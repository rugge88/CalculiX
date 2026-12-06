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
      subroutine extrapolateshell_us45(yi,yn,ipkon,inum,kon,lakon,
     &  nfield,nk,ne,mi,ndim,orab,ielorien,co,iorienloc,cflag,
     &  ielmat,thicke,ielprop,prop,i,iflag)
!
!     extrapolates field values at the integration points to the 
!     nodes for user element i of type u1
!
!     the present routine is called for each user element of type us45;
!     the field yn(j,i) contains at entry the sum of all extrapolations
!     done for component j of the variable to node i (since a node can
!     belong to n elements (not necessarily all of type user element
!     u1) at the end n extrapolated values are available
!     for this node). They are accumulated and at the end divided by n. The
!     value of n is stored in inum(i): it starts at zero and is incremented
!     by one for each extrapolation done to node i.
!       
!     the present routine cannot be used for network elements, only for
!     structural elements
!
!     INPUT:
!
!     yi(ndim,mi(1),*)   value of the variables at the integration
!                        points
!     yn(nfield,*)       sum of the extrapolated variables at the nodes
!                        from all elements treated previously
!     ipkon(i)           points to the location in field kon preceding
!                        the topology of element i
!     inum(i)            < 0: node i is a network node
!                        > 0: node i is a structural node; its value is
!                             number of extrapolations performed to this
!                             node so far
!                        =0: node i is not used
!     kon(*)             contains the topology of all elements. The
!                        topology of element i starts at kon(ipkon(i)+1)
!                        and continues until all nodes are covered. The
!                        number of nodes depends on the element label
!     lakon(i)           contains the label of element i
!     nfield             number of variables to be extrapolated
!     nk                 maximum node number in the mesh
!     ne                 maximum element number in the mesh
!     ndim               number of variables in the integration point
!                        field to be extrapolated
!     orab(7,*)          description of all local coordinate systems.
!                        (cf. List of variables and their meaning in the
!                        User's manual)
!     ielorien(i)        orientation in element i
!     co(1..3,i)         global coordinates of node i
!     iorienloc          0: extrapolated variables requested in global 
!                           coordinates
!                        1: extrapolated variables requested in local
!                           coordinates
!     cflag (char*1)     I: interpolate 3D results onto 1D/2D
!                        E: store extrapolated 1D/2D results
!                        M: store 1D section forces
!                        blank: any other case
!     ielmat(i)          material of element i
!     thicke(j,i)        thickness of layer j in node i
!     ielprop(i)         properties for element i are stored in
!                        prop(ielprop(i)+1),prop(ielprop(i)+2),....
!                        (number of properties depends on the type of
!                        element)
!     prop               property field
!     i                  number of the element for which the extrapolation
!                        is to be performed
!     iflag              -1: values for lower surface of shell requested
!                         0: values for midsurface of shell requested
!                        +1: values for upper surface of shell requested
!      
!
!     OUTPUT:
!
!     yn(nfield,*)       value of the variables at the nodes
!     inum(i)            < 0: node i is a network node
!                        > 0: node i is a structural node; inum(i)
!                             should be incremented by 1 if in the
!                             call of this routine an extrapolated value
!                             was stored for this node      
!                        =0: node i is not used
!
      implicit none
!
      character*1 cflag
      character*8 lakon(*)
!
      integer ipkon(*),inum(*),kon(*),mi(*),ne,nfield,nk,i,ndim,
     &  iorienloc,ielorien(mi(3),*),ielmat(mi(3),*),ielprop(*),iflag
!
      real*8 yi(ndim,mi(1),*),yn(nfield,*),orab(7,*),co(3,*),prop(*),
     &  thicke(mi(3),*)
!
!     START OF THIS SUBROUTINE
!
      integer indexe,j,k,node
!
      integer ibase
!
      real*8 coef(4,4),vk,vmin,vmax,dd
!
!     bilinear extrapolation of the 2x2 Gauss point values of the
!     requested thickness level to the 4 corner nodes; the 12
!     integration points are ordered jjj = k + (ii-1)*4 with the
!     thickness levels ii=1 (top, t=+1), ii=2 (mid), ii=3 (bottom)
!
      data coef/
     &     0.1339745962155613d0,-0.5d0,
     &     1.8660254037844386d0,-0.5d0,
     &     -0.5d0,0.1339745962155613d0,
     &     -0.5d0,1.8660254037844386d0,
     &     1.8660254037844386d0,-0.5d0,
     &     0.1339745962155613d0,-0.5d0,
     &     -0.5d0,1.8660254037844386d0,
     &     -0.5d0,0.1339745962155613d0/
!
!
      if(iorienloc.ne.0) then
         write(*,*) '*ERROR in extrapolate_u1'
         write(*,*) '       no local orientation for variables'
         write(*,*) '       belonging to this type of element'
         write(*,*) '       allowed'
         call exit(201)
      endif
!
      if(nfield.eq.6.and.ndim.eq.6) then
         if(iflag.eq.1) then
            ibase=1
         elseif(iflag.eq.0) then
            ibase=5
         else
            ibase=9
         endif
         indexe=ipkon(i)
         do j=1,4
            node=kon(indexe+j)
            do k=1,nfield
               vmin=min(yi(k,ibase+1,i),yi(k,ibase+2,i),
     &              yi(k,ibase+3,i),yi(k,ibase+4,i))
               vmax=max(yi(k,ibase+1,i),yi(k,ibase+2,i),
     &              yi(k,ibase+3,i),yi(k,ibase+4,i))
               dd=coef(j,1)*yi(k,ibase+1,i)+coef(j,2)
     &              *yi(k,ibase+2,i)+coef(j,3)*yi(k,ibase+3,i)
     &              +coef(j,4)*yi(k,ibase+4,i)
               vk=min(max(dd,vmin),vmax)
               yn(k,node)=yn(k,node)+vk
            enddo
            inum(node)=inum(node)+1
         enddo
      else
         write(*,*) '*ERROR in extrapolateshell_us45'
         write(*,*) '       extrapolation only coded for fields'
         write(*,*) '       with 6 entries'
         call exit(201)
      endif
!
!     END OF THIS SUBROUTINE
!
      return
      end
