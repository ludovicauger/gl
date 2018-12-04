      SUBROUTINE InterpVert(idir,ifldtype,ieps)

! idir =  1 : model -> horizontal
! idir = -1 : horizontal -> model
! idir = -2 : horizontal -> model (incr)

      use mod_kons, only : jprb, jpim, RG
      use mod_luio, only : nout
      use mod_domain, only : nlevmod, PRESH,PRESF,GEOPH,GEOPF,ahalf,bhalf,&
                               PCP,PR,PKAP,VDELB,VC,ZDELP,ZRDELP,ZLNPR,ZALPH,ZRTGR,ZRPRE,ZRPP
 
      use mod_flds, only : PRHMAX, PRHMIN, HEIGHT_HL, PGEOPF5, PORO, PPS, Cub1, Cub2  
      use mod_radar, only : idim, jdim, kdim, kmn, kmx
      use mod_mpi, only : myproc
      use mod_intf, only : nrspline, nrsplint, mygpxyb, mygppref

      implicit none

      integer, intent(in) :: idir, ifldtype, ieps

      integer(kind=jpim) :: i, j, k, kk, kp1, kpn

      real(kind=jprb) :: yp1, ypn, xx(1:nlevmod), yy(1:nlevmod), y2(1:nlevmod) 

!! (Natural) Spline vertical interpolation y''(1)=0 , y''(n)=0, by default
!

      yp1=1.0E+30_jprb
      ypn=1.0E+30_jprb

      SELECT CASE ( idir )

! model -> Horizontal

      CASE ( 1 ) 

      write(nout(myproc),*) 'InterpVert: Running with mode 1 , Model -> Horizontal'

      do i=1,idim
      do j=1,jdim

      PRESH(nlevmod)=PPS(i,j)
      do k=0,nlevmod-1
      PRESH(k)=ahalf(k)+bhalf(k)*PRESH(nlevmod)
      enddo

      call mygpxyb(nlevmod,VDELB(:),VC(:),PRESH(:),&
    & ZDELP(:),ZRDELP(:),ZLNPR(:),ZALPH(:),ZRTGR(:),ZRPRE(:),ZRPP(:))

      call mygppref(nlevmod,ahalf,bhalf,ZALPH,PRESH,PRESF)
    
      ONMODLVLS1 : do k=1,nlevmod
      xx(k)=PGEOPF5(i,j,nlevmod-k+1)/RG
      yy(k)=Cub1(i,j,nlevmod-k+1)
      if ( ifldtype == 1 ) yy(k)=PRESF(nlevmod-k+1)
      enddo ONMODLVLS1 

      call nrspline(xx(1:nlevmod),yy(1:nlevmod),yp1,ypn,y2(1:nlevmod))

      ONHZLVLS1 : do k=1,nlevmod

      if ( HEIGHT_HL(k) < xx(1) ) then
      Cub2(i,j,k)=Cub1(i,j,nlevmod)
      if ( ifldtype == 1 ) Cub2(i,j,k)=PRESF(nlevmod)
      cycle ONHZLVLS1
      endif

      if ( HEIGHT_HL(k) > xx(nlevmod) ) then
      Cub2(i,j,k)=Cub1(i,j,1)
      if ( ifldtype == 1 ) Cub2(i,j,k)=PRESF(1)
      cycle ONHZLVLS1
      endif

      Cub2(i,j,k)= nrsplint(xx(1:nlevmod),yy(1:nlevmod),y2(1:nlevmod),HEIGHT_HL(k)) 

      if ( ifldtype == 1 ) Cub2(i,j,k)=min(Cub2(i,j,k),PRESF(nlevmod))
      enddo ONHZLVLS1

      enddo
      enddo

! horizontal -> model

      CASE ( -1 )

      write(nout(myproc),*) 'InterpVert: Running with mode -1 , Horizontal -> Model'

      if ( kmn < 0 .or. kmx < kmn ) then
      write(*,*) 'InterpVert: kmn < 0 .or. kmx < kmn? '
      call abort 
      endif 

      do i=1,idim
      do j=1,jdim

      PRESH(nlevmod)=PPS(i,j)
      do k=0,nlevmod-1
      PRESH(k)=ahalf(k)+bhalf(k)*PRESH(nlevmod)
      enddo

      call mygpxyb(nlevmod,VDELB(:),VC(:),PRESH(:),&
    & ZDELP(:),ZRDELP(:),ZLNPR(:),ZALPH(:),ZRTGR(:),ZRPRE(:),ZRPP(:))

      call mygppref(nlevmod,ahalf,bhalf,ZALPH,PRESH,PRESF)

      if ( ifldtype == 1 ) then
      Cub2(i,j,:)=PRESF(:)
      cycle
      endif

      kk=0
      ONHZLVLS2 : do k=kmn,kmx,-1
      if ( HEIGHT_HL(k) <= PGEOPF5(i,j,nlevmod)/RG ) cycle
      kk=kk+1
      xx(kk)=HEIGHT_HL(k)
      yy(kk)=Cub1(i,j,k)
      enddo ONHZLVLS2

      call nrspline(xx(1:kk),yy(1:kk),yp1,ypn,y2(1:kk))

      ONMODLVLS2 : do k=1,nlevmod

      if ( PGEOPF5(i,j,k)/RG < xx(1) .or. PGEOPF5(i,j,k)/RG > xx(kk) ) then
      Cub2(i,j,k)=Cub1(i,j,k)
      cycle ONMODLVLS2
      endif

      Cub2(i,j,k)= nrsplint(xx(1:kk),yy(1:kk),y2(1:kk),PGEOPF5(i,j,k)/RG) 

      enddo ONMODLVLS2

      enddo
      enddo 

      CASE (-2)

      write(nout(myproc),*) 'InterpVert: Running with mode -2 , Horizontal -> Model (only Incr)'

      if ( kmn < 0 .or. kmx < kmn ) then
      write(*,*) 'InterpVert: kmn < 0 .or. kmx < kmn? '
      call abort
      endif

      if ( ifldtype == 1 ) then
      write(*,*) 'InterpVert: ifldtype == 1 not allowed'
      call abort 
      endif

      ONI : do i=1,idim
      ONJ : do j=1,jdim

      kk=0
      ONHZLVLS3 : do k=kmx+1,kmn-1,-1
      if ( HEIGHT_HL(k) <= PGEOPF5(i,j,nlevmod)/RG ) cycle ONHZLVLS3
      kk=kk+1
      if ( kk == 1 ) kp1=k
      xx(kk)=HEIGHT_HL(k)
      yy(kk)=Cub1(i,j,k)
      enddo ONHZLVLS3

      kpn=kp1-kk+1

      if ( kk <= 2 ) then
      Cub2(i,j,:)=Cub1(i,j,:)
      cycle ONJ 
      endif
  
! For this case we know that the interpolating function is zero outside the interval
! remove "natural splines"
 
      yp1=yy(2)/(HEIGHT_HL(kp1-1)-HEIGHT_HL(kp1+1))
      ypn=-yy(kk-1)/(HEIGHT_HL(kpn-1)-HEIGHT_HL(kpn+1))

      call nrspline(xx(1:kk),yy(1:kk),yp1,ypn,y2(1:kk))

      ONMODLVLS3 : do k=1,nlevmod

      if ( PGEOPF5(i,j,k)/RG < xx(1) .or. PGEOPF5(i,j,k)/RG > xx(kk) ) then
      Cub2(i,j,k)=0.0_jprb 
      cycle ONMODLVLS3
      endif

      Cub2(i,j,k)= nrsplint(xx(1:kk),yy(1:kk),y2(1:kk),PGEOPF5(i,j,k)/RG) 

      enddo ONMODLVLS3

      enddo ONJ
      enddo ONI 

      CASE DEFAULT

      write(*,*) 'InterpVert: ERROR wrong idir=',idir 
      call abort

      END SELECT

      if ( ieps == 1 ) where ( Cub2 <= epsilon(RG) ) Cub2=0.0_jprb

      if ( ieps == 2 ) then
      where ( Cub2 < PRHMIN ) Cub2=PRHMIN 
      where ( Cub2 > PRHMAX ) Cub2=PRHMAX
      endif

      END SUBROUTINE InterpVert
