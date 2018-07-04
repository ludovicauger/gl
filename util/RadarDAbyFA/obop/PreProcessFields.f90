      SUBROUTINE PreProcessFields

      use mod_kons
      use mod_domain, only : nlevmod, ahalf, bhalf, PRESH, PRESF, GEOPH, GEOPF, PCP, PR, PKAP, VDELB, VC, &
                             ZDELP, ZRDELP, ZLNPR, ZALPH, ZRTGR, ZRPRE, ZRPP

      use mod_flds, only :  PPS,PORO,PTF5o,PQF5o,PUF5o,PVF5o,PCLWF5o,PCIWF5o,PSWF5o,PRWF5o,PGWF5o,&
                            PTF5,PQF5,PUF5,PVF5,PCLWF5,PCIWF5,PSWF5,PRWF5,PGWF5,&
                            PGEOPF5,PGEOPH5,PPRESF5,VR,REF,PRH,PRHo,Cub1,Cub2,HEIGHT_HL,&
                            sigVR,sigT,sigQ,sigRH,nbinshl 

      use mod_radar, only : idim,jdim,radaralt
      use mod_luio, only : nout 
      use mod_nml, only : lhydro
      use mod_mpi, only : myproc
      use mod_intf, only : mygprcp1, mygprcp2, mygpxyb, mygppref, mygpgeo

      implicit none

      real(kind=jprb) :: low, hgh
      real(kind=jprb) :: bmn, bmx, bsize
      integer(kind=jpim) :: iv, ifldtype, ieps 
      integer(kind=jpim) :: i,j,k
      integer(kind=jpim) :: cc(1:nbinshl), cd(1:nbinshl), ipos(1) 

      character(len=6) :: clabell
      real(kind=JPRB) :: maxi,mini,mean,stdev

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!! Compute pressure at full levels and geopotential 
!        

    do i=1,idim
    do j=1,jdim

      if (lhydro) then
      call mygprcp1(nlevmod,PQF5o(i,j,:),PCIWF5o(i,j,:),&
                            PCLWF5o(i,j,:),PRWF5o(i,j,:),PSWF5o(i,j,:),PGWF5o(i,j,:),&
                            PCP(:),PR(:),PKAP(:))
      else
      call mygprcp2(nlevmod,PQF5o(i,j,:),PCP(:),PR(:),PKAP(:))
      endif

      PRESH(nlevmod)=PPS(i,j)
      do k=0,nlevmod-1
      PRESH(k)=ahalf(k)+bhalf(k)*PRESH(nlevmod)
      enddo

      call mygpxyb(nlevmod,VDELB(:),VC(:),PRESH(:),ZDELP(:),ZRDELP(:),ZLNPR(:),ZALPH(:),ZRTGR(:),ZRPRE(:),ZRPP(:))

      call mygppref(nlevmod,ahalf,bhalf,ZALPH,PRESH,PRESF)
      PPRESF5(i,j,:)=PRESF(:)

      GEOPH(nlevmod)=PORO(i,j)
      call mygpgeo(nlevmod,GEOPH(:),GEOPF(:),PTF5o(i,j,:),PR(:),ZLNPR(:),ZALPH(:))

      PGEOPH5(i,j,:)=GEOPH(:)
      PGEOPF5(i,j,:)=GEOPF(:)

    enddo
    enddo

!!!!!!!!!!!!!!!!!!!!!!
!! compute horizontal levels = HEIGHT_HL ( mode of PGEOPH5 )
!
    do k=1,nlevmod
    bmn=minval(PGEOPH5(1:idim,1:jdim,k))/RG
    bmx=maxval(PGEOPH5(1:idim,1:jdim,k))/RG
    bsize=(bmx-bmn)/nbinshl
    cc=0
    cd=0
    ipos=0
    do i=1,nbinshl
    cc(i)=count( PGEOPH5(1:idim,1:jdim,k)/RG <= ( bmn + i * bsize ) )
    if ( i > 1 ) cd(i)=cc(i)-cc(i-1)
    enddo
    cd(1)=cc(1)
    ipos=maxloc(cd(1:nbinshl))
        if ( ipos(1) < 1 .or. ipos(1) > nbinshl ) then
        write(*,*) 'ipos(1) < 1 .or. ipos(1) > nbinshl ?'
        call abort
        endif
    HEIGHT_HL(k)=bmn + ( ipos(1) - 0.5 ) * bsize
    write(nout(myproc),'(A,I3,A,F8.1,A,F8.1,X,F8.1,A,F8.1)') &
    'PreProcessFields:Level ',k,' HEIGHT_HL ',HEIGHT_HL(k),' [bmn, bmx] ',bmn,bmx,' HEIGHT_HL-radaralt ',HEIGHT_HL(k)-radaralt
    enddo

!!!!!!!!!!!!!!!!!!!!!!!!!
!! PRHo in model levels
!
    if ( lhydro ) then
    PTF5=PTF5o
    PQF5=PQF5o
    call mygprh
    PRHo = PRH
    endif

!!!!!!!!!!!!!!!
!! (Natural) Spline vertical interpolation from Model levels to Horizontal Levels
!
    do i=1,10
    if ( i >= 6 .and. .not.lhydro ) cycle 
    ifldtype=0
    ieps=0
    Cub1(:,:,:)=0.0_JPRB
    if ( i == 1  ) Cub1=PUF5o 
    if ( i == 2  ) Cub1=PVF5o
    if ( i == 3  ) Cub1=PTF5o
    if ( i == 4  ) ifldtype=1 
    if ( i == 5  ) Cub1=PQF5o 
    if ( i == 6  ) Cub1=PCLWF5o
    if ( i == 7  ) Cub1=PCIWF5o
    if ( i == 8  ) Cub1=PRWF5o
    if ( i == 9  ) Cub1=PGWF5o
    if ( i == 10 ) Cub1=PSWF5o
    if ( i >= 5  ) ieps=1

    call InterpVert(1,ifldtype,ieps)

    if ( i == 1  ) PUF5=Cub2
    if ( i == 2  ) PVF5=Cub2
    if ( i == 3  ) PTF5=Cub2
    if ( i == 4  ) PPRESF5=Cub2
    if ( i == 5  ) PQF5=Cub2
    if ( i == 6  ) PCLWF5=Cub2
    if ( i == 7  ) PCIWF5=Cub2
    if ( i == 8  ) PRWF5=Cub2
    if ( i == 9  ) PGWF5=Cub2
    if ( i == 10 ) PSWF5=Cub2

    enddo

!!!!!!!!!!!!!!!!!!!
!! calculate VR on horizontal levels 
!
    call mydopplsim2(-1)

!!!!!!!!!!!!!!!!!!!!!!!!!!
!! compute REF (in mm6/m3) and RH on horizontal levels 
!
    if (lhydro) then
    call ref_eqv
    call mygprh
    endif

!!!!!!!!!!!!!!!!!!!!!!!!!
!! Diagnose 
!
    call Fnorm(PORO(1:idim,1:jdim),idim*jdim,maxi,mini,mean,stdev,'PORO  ',.TRUE.)

    call Fnorm(PPS(1:idim,1:jdim),idim*jdim,maxi,mini,mean,stdev,'PPS   ',.TRUE.)

    do k=1,nlevmod
    clabell(1:4)='T   '
    write(clabell(5:6),'(I2.2)') k
    call Fnorm(PTF5(1:idim,1:jdim,k),idim*jdim,maxi,mini,mean,stdev,clabell(1:6),.TRUE.)
    sigT(k)=stdev
    enddo

    do k=1,nlevmod
    clabell(1:4)='Q   '
    write(clabell(5:6),'(I2.2)') k
    call Fnorm(PQF5(1:idim,1:jdim,k),idim*jdim,maxi,mini,mean,stdev,clabell(1:6),.TRUE.)
    sigQ(k)=stdev
    enddo

    do k=1,nlevmod
    clabell(1:4)='P   '
    write(clabell(5:6),'(I2.2)') k
    call Fnorm(PPRESF5(1:idim,1:jdim,k),idim*jdim,maxi,mini,mean,stdev,clabell(1:6),.TRUE.)
    enddo

    do k=1,nlevmod
    clabell(1:4)='VR  '
    write(clabell(5:6),'(I2.2)') k
    call Fnorm(VR(1:idim,1:jdim,k),idim*jdim,maxi,mini,mean,stdev,clabell(1:6),.TRUE.)
    sigVR(k)=stdev
    enddo

    if ( lhydro ) then

    do k=1,nlevmod
    clabell(1:4)='CLW '
    write(clabell(5:6),'(I2.2)') k
    call Fnorm(PCLWF5(1:idim,1:jdim,k),idim*jdim,maxi,mini,mean,stdev,clabell(1:6),.TRUE.)
    enddo

    do k=1,nlevmod
    clabell(1:4)='CIW '
    write(clabell(5:6),'(I2.2)') k
    call Fnorm(PCIWF5(1:idim,1:jdim,k),idim*jdim,maxi,mini,mean,stdev,clabell(1:6),.TRUE.)
    enddo

    do k=1,nlevmod
    clabell(1:4)='RW  '
    write(clabell(5:6),'(I2.2)') k
    call Fnorm(PRWF5(1:idim,1:jdim,k),idim*jdim,maxi,mini,mean,stdev,clabell(1:6),.TRUE.)
    enddo

    do k=1,nlevmod
    clabell(1:4)='GW  '
    write(clabell(5:6),'(I2.2)') k
    call Fnorm(PGWF5(1:idim,1:jdim,k),idim*jdim,maxi,mini,mean,stdev,clabell(1:6),.TRUE.)
    enddo

    do k=1,nlevmod
    clabell(1:4)='SW  '
    write(clabell(5:6),'(I2.2)') k
    call Fnorm(PSWF5(1:idim,1:jdim,k),idim*jdim,maxi,mini,mean,stdev,clabell(1:6),.TRUE.)
    enddo

    do k=1,nlevmod
    clabell(1:4)='REF '
    write(clabell(5:6),'(I2.2)') k
    call Fnorm(REF(1:idim,1:jdim,k),idim*jdim,maxi,mini,mean,stdev,clabell(1:6),.TRUE.)
    enddo

    do k=1,nlevmod
    clabell(1:4)='RH  '
    write(clabell(5:6),'(I2.2)') k
    call Fnorm(PRH(1:idim,1:jdim,k),idim*jdim,maxi,mini,mean,stdev,clabell(1:6),.TRUE.)
    sigRH(k)=stdev
    enddo

    endif

    END SUBROUTINE PreProcessFields
