!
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
!     stiffness and mass of the UM6 continuum-shell user element:
!     8-node hex, 3 dofs per node, layered 3D J2 flow plasticity
!     with per-(gp,layer) state (see um6_sub.f and
!     UM4_CONVENTIONS.md section 11)
!
      subroutine e_c3d_um6(co,kon,lakonl,p1,p2,omx,bodyfx,nbody,s,sm,
     &  ff,nelem,nmethod,elcon,nelcon,rhcon,nrhcon,alcon,nalcon,alzero,
     &  ielmat,ielorien,norien,orab,ntmat_,
     &  t0,t1,ithermal,vold,iperturb,nelemload,
     &  sideload,xload,nload,idist,sti,stx,iexpl,plicon,
     &  nplicon,plkcon,nplkcon,xstiff,npmat_,dtime,
     &  matname,mi,ncmat_,mass,stiffness,buckling,rhsi,intscheme,
     &  ttime,time,istep,iinc,coriolis,xloadold,reltime,
     &  ipompc,nodempc,coefmpc,nmpc,ikmpc,ilmpc,veold,
     &  ne0,ipkon,thicke,
     &  integerglob,doubleglob,tieset,istartset,iendset,ialset,ntie,
     &  nasym,nstate_,xstateini,xstate,ielprop,prop)
!
      implicit none
      integer um4pl_active
!
      character*8 lakonl
      character*80 matname(*)
      character*80 sideload(*)
      character*1 tieset(3,*)
!
      integer kon(*),ipkon(*),mi(*),nelcon(2,*),nrhcon(*),
     &  nalcon(2,*),ielmat(mi(3),*),ielorien(mi(3),*),norien,
     &  ipompc(*),
     &  nodempc(3,*),nmpc,ikmpc(*),ilmpc(*),ne0,istartset(*),
     &  iendset(*),ialset(*),ntie,integerglob(*),nasym,
     &  nplicon(0:ntmat_,*),nplkcon(0:ntmat_,*),npmat_,nstate_,
     &  ielprop,nelemload(2,*),nload,idist,ithermal(2),iexpl,
     &  nelem,nmethod,iperturb(2),ntmat_,ncmat_,intscheme,
     &  istep,iinc,mass,stiffness,buckling,rhsi,nbody,imat,nope,
     &  indexe,konl(8),i,j,ll
!
      real*8 xstate(nstate_,mi(1),*),xstateini(nstate_,mi(1),*)
      real*8 stini(7,20)
      real*8 co(3,*),vold(0:mi(2),*),rho,s(60,60),sm(60,60),
     &  ff(60),p1(3),p2(3),omx,bodyfx(3),alzero(*),orab(7,*),
     &  t0(*),t1(*),xload(2,*),xloadold(2,*),reltime,prop(*),
     &  elcon(0:ncmat_,ntmat_,*),plicon(0:2*npmat_,ntmat_,*),
     &  plkcon(0:2*npmat_,ntmat_,*),xstiff(27,mi(1),*),
     &  sti(6,mi(1),*),stx(6,mi(1),*),rhcon(0:1,ntmat_,*),
     &  alcon(0:6,ntmat_,*),thicke(mi(3),*),coefmpc(*),
     &  veold(0:mi(2),*),doubleglob(*),dtime,ttime,time,coriolis,
     &  E,un,ueg(24),Kmat(24,24),Mmat(24,24),Xg(8,3)
!
      intent(in) co,kon,lakonl,p1,p2,omx,bodyfx,nbody,
     &  nelem,elcon,nelcon,rhcon,nrhcon,alcon,nalcon,alzero,
     &  ielmat,ielorien,norien,orab,ntmat_,
     &  t0,t1,ithermal,vold,iperturb,nelemload,
     &  sideload,nload,idist,sti,stx,iexpl,plicon,
     &  nplicon,plkcon,nplkcon,xstiff,npmat_,dtime,
     &  matname,mi,ncmat_,mass,stiffness,buckling,rhsi,intscheme,
     &  ttime,time,istep,iinc,coriolis,xloadold,reltime,
     &  ipompc,nodempc,coefmpc,nmpc,ikmpc,ilmpc,veold,
     &  ne0,ipkon,thicke,
     &  integerglob,doubleglob,tieset,istartset,iendset,ialset,ntie,
     &  nasym,ielprop,prop
!
      intent(inout) s,sm,ff,xload,nmethod
!
      indexe=ipkon(nelem)
      nope=8
      do i=1,nope
        konl(i)=kon(indexe+i)
      enddo
      imat=ielmat(1,nelem)
      E=elcon(1,1,imat)
      un=elcon(2,1,imat)
      rho=rhcon(1,1,imat)
      do i=1,8
        do j=1,3
          Xg(i,j)=co(j,konl(i))
!     NLGEOM: use the current configuration (same convention as
!     the native elements in e_c3d: q = xl + voldl)
          if((iperturb(1).eq.1).or.(iperturb(2).eq.1)) then
            Xg(i,j)=Xg(i,j)+vold(j,konl(i))
          endif
        enddo
      enddo
!
      if(ithermal(1).ne.0) then
        write(*,*) '*ERROR in e_c3d_um6: thermal loading not'
        write(*,*) '       supported for UM6'
        call exit(201)
      endif
!
      if(um4pl_active(nplicon,ntmat_,npmat_,imat).eq.1) then
        if(nstate_.lt.7.or.mi(1).lt.20) then
          write(*,*) '*ERROR in e_c3d_um6: UM6 needs per-point state:'
          write(*,*) '       *DEPVAR 7 on the material and'
          write(*,*) '       *USER ELEMENT,TYPE=UM6,...,INTEGRATION'
          write(*,*) '       POINTS=20'
          call exit(201)
        endif
        do i=1,7
          do ll=1,20
            stini(i,ll)=xstateini(i,ll,nelem)
          enddo
        enddo
      endif
!
      do i=1,8
        do j=1,3
          ueg(j+3*(i-1))=vold(j,konl(i))
        enddo
      enddo
!
      call um6_K(Xg,ueg,E,un,rho,plicon,nplicon,npmat_,
     &     ntmat_,imat,um4pl_active(nplicon,ntmat_,npmat_,imat),
     &     stini,Kmat,Mmat)
!
      do i=1,24
        do j=1,24
          s(i,j)=Kmat(i,j)
          sm(i,j)=Mmat(i,j)
        enddo
      enddo
!
      return
      end
