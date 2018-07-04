      subroutine DisplaceFLD(ifld,ifld2d,klev,lspline)

      use mod_kons
      use mod_luio, only : nout
      use mod_radar, only : idim, jdim    
      use mod_radarobop, only : Wdist
      use mod_fldalgn, only : edata,qdata,oedata,gradx,grady,gradxy,ProxyBounds,field2dragBounds 
      use mod_mpi, only : myproc
      use mod_nml, only : verboselev
      use mod_intf, only : nrbcuint

      implicit none

      integer, intent(in) :: ifld, ifld2d, klev
      logical, intent(in) :: lspline
 
      integer :: i, j, nx, ny

      real(jprb), dimension(4) :: y,y1,y2,y12
      real(jprb) :: t,u
      real(jprb), dimension(2,2) :: ya
      real(jprb) :: x1l,x1u,x2l,x2u,x1,x2,dx1,dx2
      real(jprb) :: ansy,ansy1,ansy2
      real(jprb) :: LowB, UpB

      integer :: minq1l, maxq1u, minq2l, maxq2u

!!!!!!!!!!!!!
!! Executables
!
      nx=idim
      ny=jdim
!
!!
!
      if ( ifld2d == 0 ) then
      LowB=ProxyBounds(ifld,klev,1)
      UpB =ProxyBounds(ifld,klev,2)
      else
      LowB=field2dragBounds(ifld2d,klev,1)
      UpB =field2dragBounds(ifld2d,klev,2)
      endif

      minq1l=0
      maxq1u=0
      minq2l=0
      maxq2u=0

      do i=1,nx
      do j=1,ny

      edata(i,j,ifld+2)=edata(i,j,ifld)
      if ( Wdist(i,j,klev) < epsilon(LowB) ) cycle 

! x - dislacement

      x1l=floor(i - qdata(i,j,oedata(ifld,1)) * Wdist(i,j,klev) ,kind=jprb)
      x1=real(i,kind=jprb) - qdata(i,j,oedata(ifld,1)) * Wdist(i,j,klev) 

      dx1=x1-x1l

       if ( dx1 < 0 ) then
        write(*,*) 'DisplaceFLD:ERROR dx1 < 0; x1l, x1, dx1, qdata(i,j,1) W ',x1l, x1, dx1, qdata(i,j,oedata(ifld,1)),Wdist(i,j,klev)
        call abort 
      endif

      x1u=x1l+1.0_jprb

      if ( x1l < 1 ) then

      write(nout(myproc),*) 'DisplaceFLD:WARNING x1l < 1 (x1l,x1u) ',x1l,x1u,' (i,j) ',i,j,' qdata(i,j,1) W ',&
                  qdata(i,j,oedata(ifld,1)),Wdist(i,j,klev) 
      minq1l=minq1l+1.

      x1l=1.0_jprb
      x1=1.0_jprb
      x1u=2.0_jprb
      endif

      if ( x1u > nx ) then

      if ( i /= nx ) then
      write(nout(myproc),*) 'DisplaceFLD:WARNING x1u > nx (x1l,x1u) ',x1l,x1u,' (i,j) ',i,j,' qdata(i,j,1) W ',&
                  qdata(i,j,oedata(ifld,1)),Wdist(i,j,klev)
      maxq1u=maxq1u+1.
      endif

      x1l=nx-1.0_jprb
      x1=nx
      x1u=nx
      endif


! y - displacement

      x2l=floor(j - qdata(i,j,oedata(ifld,2)) * Wdist(i,j,klev) ,kind=jprb)
      x2=real(j,kind=jprb) - qdata(i,j,oedata(ifld,2)) * Wdist(i,j,klev) 

      dx2=x2-x2l

      if ( dx2 < 0 ) then
        write(nout(myproc),*) 'DisplaceFLD:ERROR dx2 < 0 ; x2l, x2, dx2, qdata(i,j,2) W ',x2l, x2, dx2, qdata(i,j,oedata(ifld,2)),&
                    Wdist(i,j,klev)
        call abort 
      endif

      x2u=x2l+1.

      if ( x2l < 1 ) then

      write(nout(myproc),*) 'DisplaceFLD:WARNING x2l < 1 (x2l,x2u) ',x2l,x2u,' (i,j) ',i,j,' qdata(i,j,1) W ',&
                  qdata(i,j,oedata(ifld,2)),Wdist(i,j,klev)
      minq2l=minq2l+1.

      x2l=1.0_jprb
      x2=1.0_jprb
      x2u=2.0_jprb
      endif

      if ( x2u > ny ) then

      if ( j /= ny ) then
      write(nout(myproc),*) 'DisplaceFLD:WARNING x2u > ny (x2l,x2u) ',x2l,x2u,' (i,j) ',i,j,' qdata(i,j,2) W ',&
                  qdata(i,j,oedata(ifld,2)),Wdist(i,j,klev)
      maxq2u=maxq2u+1.
      endif

      x2l=ny-1.0_jprb
      x2=ny
      x2u=ny
      endif

      if ( lspline ) then 

      y(1)=edata(int(x1l),int(x2l),ifld)
      y(2)=edata(int(x1u),int(x2l),ifld)
      y(3)=edata(int(x1u),int(x2u),ifld)
      y(4)=edata(int(x1l),int(x2u),ifld)

      y1(1)=gradx(int(x1l),int(x2l),ifld)
      y1(2)=gradx(int(x1u),int(x2l),ifld)
      y1(3)=gradx(int(x1u),int(x2u),ifld)
      y1(4)=gradx(int(x1l),int(x2u),ifld)

      y2(1)=grady(int(x1l),int(x2l),ifld)
      y2(2)=grady(int(x1u),int(x2l),ifld)
      y2(3)=grady(int(x1u),int(x2u),ifld)
      y2(4)=grady(int(x1l),int(x2u),ifld)

      y12(1)=gradxy(int(x1l),int(x2l),ifld)
      y12(2)=gradxy(int(x1u),int(x2l),ifld)
      y12(3)=gradxy(int(x1u),int(x2u),ifld)
      y12(4)=gradxy(int(x1l),int(x2u),ifld)

      call nrbcuint(y,y1,y2,y12,x1l,x1u,x2l,x2u,x1,x2,ansy,ansy1,ansy2)

      else

      t=(x1-x1l)/(x1u-x1l)
      u=(x2-x2l)/(x2u-x2l)

      ya(1,1)=edata(int(x1l),int(x2l),ifld)
      ya(2,1)=edata(int(x1u),int(x2l),ifld)
      ya(1,2)=edata(int(x1u),int(x2u),ifld)
      ya(2,2)=edata(int(x1l),int(x2u),ifld)

      ansy=(1.0_jprb-t)*(1.0_jprb-u)*ya(1,1) + t*(1.0_jprb-u)*ya(2,1) + t*u*ya(2,2) + (1.0_jprb-t)*u*ya(1,2)

      endif

      edata(i,j,ifld+2)=min( max( ansy, LowB), UpB )

      enddo
      enddo

      if ( minq1l > 0 .or. maxq1u > 0 .or. minq2l > 0 .or. maxq2u > 0 ) then
      write(nout(myproc),*) 'DisplaceFLD:WARNING #cases (x1l < 1 ) ',minq1l,' #cases (x1u > nx) ',maxq1u
      write(nout(myproc),*) 'DisplaceFLD:WARNING #cases (x2l < 1 ) ',minq2l,' #cases (x2u > ny) ',maxq2u
      endif

      end subroutine DisplaceFLD 
