      SUBROUTINE RadarObOp

      use mod_kons, only : jprb, jpim, missing
      use mod_luio, only : nout
      use mod_radar, only : idim, jdim,  kmn, kmx, kdim, rdnam, radaralt, ldiskmask, wmoid 
      use mod_flds, only : nlevmod, mxfldalgnlev, HEIGHT_HL 
      use mod_radarobop
      use mod_nml, only : verboselev
      use mod_mpi, only : myproc
      use mod_intf, only : WeightFun4

      implicit none 

      logical, allocatable :: lmask(:,:,:)
      logical, allocatable :: levelmask(:)
      integer, allocatable :: levnum(:)

      integer(kind=jpim) :: i,j,k,kk,isc,icc
      character(len=6) :: clabell

      real(kind=jprb) :: norm
      real(kind=jprb) :: thrhold, heightlmin, heightlmax

! File structure
! H(isc=1, 1:kdim)

      ! 
      !! executables  
      !

      call initialize_gaussw(nlevmod,nscans)

      allocate ( lmask(idim,jdim,nscans), levelmask(nlevmod), levnum(nlevmod) )

! default values

      heightlmin=radaralt + 300.
      heightlmax=radaralt + 4000.
      
! ALMERIA 
      if ( wmoid == 08489 ) then
      heightlmin=radaralt + 500.
      heightlmax=radaralt + 5500.
      endif

! BARCELONA 
      if ( wmoid == 08179 ) then
      heightlmin=radaralt + 300.    
      heightlmax=radaralt + 4000.
      endif 

! MURCIA
      if ( wmoid == 08364 ) then
      heightlmin=radaralt + 300. 
      heightlmax=radaralt + 4000
      endif

! VALENCIA
      if ( wmoid == 08289 ) then
      heightlmin=radaralt + 300.
      heightlmax=radaralt + 4000.
      endif

! MADRID
      if ( wmoid == 08228 ) then
      heightlmin=radaralt + 300.
      heightlmax=radaralt + 4000.
      endif

!PALMA
      if ( wmoid == 08308 ) then
      heightlmin=radaralt + 300.
      heightlmax=radaralt + 4000.
      endif 

!
!! Fisrt Loop to determine vertical extent
!

      write(nout(myproc),*) 'RadarObOp:',trim(adjustl(rdnam)),' radaralt=',radaralt

      do k=1,nlevmod
      levnum(k)=k
      levelmask(k)=.FALSE.

      if ( HEIGHT_HL(k) > heightlmax .or. HEIGHT_HL(k) < heightlmin ) cycle

      lmask=.FALSE.

      do i=1,idim
      do j=1,jdim
 
       call WeightFun4(i,j)
     
       do isc=1,nscans 
       if ( GAUSSW4(k,isc) > MinWeight .and. ldiskmask(i,j,isc) ) lmask(i,j,isc)=.TRUE.   
       enddo

      enddo
      enddo

       icc=0
       norm=0.0
       do isc=1,nscans
       icc=icc + count(lmask(:,:,isc))
       norm=norm + count(ldiskmask(:,:,isc))
       enddo

      thrhold=100.*icc/(norm/nscans)

      if ( thrhold > 100.*MinPctgGP2 ) levelmask(k)=.TRUE.

      write(nout(myproc),*) 'RadarObOp:',trim(adjustl(rdnam)),' k= ',k,' icc= ',icc,' thrhold= ',thrhold,' lmsk=',levelmask(k) 

      enddo ! on levels  
!!
!
      kmn=minloc(levnum,1,levelmask)
      kmx=maxloc(levnum,1,levelmask)
      kdim=kmx-kmn+1

      write(nout(myproc),*) 'RadarObOp:',trim(adjustl(rdnam)),' Dimensions : kmn= ',kmn,' kmx= ',kmx,' kdim= ',kdim

      if ( kdim > mxfldalgnlev ) then
      write(*,*) 'RadarObOp: kdim > mxfldalgnlev'
      CALL abort 
      endif
!!
!
      call initialize_RadarObOp(idim,jdim,kdim,nscans)

      HRADAROBOP(:,:,:,:)=0.0_jprb 
      lmask=.FALSE.

      do i=1,idim
      do j=1,jdim

       call WeightFun4(i,j)

       do isc=1,nscans

       if ( .not.ldiskmask(i,j,isc) ) cycle

       norm=0.0

! only for levels previously defined: this does not mean that  GAUSSW4 > MinWeight for all (i,j,k) because the
! previous filter is an aggregate on all scans 

        do k=1,kdim

        kk=k+kmn-1

        if ( GAUSSW4(kk,isc) == missing )  cycle 

        HRADAROBOP(i,j,k,isc) = GAUSSW4(kk,isc) 

        norm = norm + HRADAROBOP(i,j,k,isc)

        enddo ! on levels 

        if ( norm > epsilon(missing) ) then
        HRADAROBOP(i,j,:,isc)=HRADAROBOP(i,j,:,isc)/norm 
        lmask(i,j,isc)=.TRUE.
        else
        HRADAROBOP(i,j,:,isc)=0.0_jprb
        endif
 
       enddo ! on scans

      enddo
      enddo

! check

      do isc=1,nscans
      if ( count( lmask(:,:,isc) .and. .not.ldiskmask(:,:,isc) ) > 0 ) then
      write(*,*) 'RadarObOp:',trim(adjustl(rdnam)),' wmoid=',wmoid,' isc=',isc,' OBOP INCONSISTENT with ldiskmask' 
      CALL abort
      endif 
      enddo  

! verbose

      IF ( verboselev == 1 ) THEN

      do isc=1,nscans
      write(nout(myproc),*) 'RadarObOp:'
      write(nout(myproc),*) 'RadarObOp:',trim(adjustl(rdnam)),' wmoid=',wmoid,' isc=',isc 
      do k=1,kdim
      kk=k+kmn-1
      clabell='      '
      clabell(1:1)='H'
      write(clabell(2:2),'(I1.1)') isc
      write(clabell(5:6),'(I2.2)') kk
      write(nout(myproc),'(A11,A6,A8,F8.5,A8,F8.5)') &
      'RadarObOp: ',clabell(1:6),' max(H) ',maxval(HRADAROBOP(:,:,k,isc)),' min(H) ',minval(HRADAROBOP(:,:,k,isc))
      enddo
      write(nout(myproc),*) 'RadarObOp:'
      enddo

      ENDIF
!
     deallocate(lmask,levelmask,levnum)

     END SUBROUTINE RadarObOp
