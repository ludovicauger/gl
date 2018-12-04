      SUBROUTINE readFG(cmode)

      use mod_nml, only : lhydro, loclist, altdlist
      use mod_mpi, only : myproc, nproc
      use mod_luio, only : nout, lunfg, fnamfg

      use mod_domain

      use typez   
      use spectral
      use cadre
      use griblist
      use fa_and_grib

      implicit none

      character(len=3), intent(in) :: cmode

      integer(kind=jpim) :: i, j, k, l, nx,ny,nz,luo, ii, jj, i1, i2 
!
      real(kind=jprb), allocatable :: hmfld_e(:,:), spfld(:), wrk(:)
      integer, allocatable :: indexhydro(:,:), index2(:,:), index(:)
!
      type(gribkey)  :: key
      type(trans)   :: tab

      integer(kind=jpim) :: ibari,ibari2,ierr,jlev,knrec
!
      logical :: lfile
      logical, allocatable :: lmask(:,:)

      INTEGER(kind=jpim) :: iret
      CHARACTER(len=16) ::  cname,startrec

      INTEGER(KIND=jpim) ilen,ipos,&
           kngrib,knbits,kstron,&
           puila

      LOGICAL :: lexists,lspectral

      integer ::  nlon, nlat, nlev
      real(kind=jprb) :: dum1, dum2, dum3, dum4
      character(len=6) :: clab

    !
    !! Executables !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
    !

      if ( myproc /= 1 ) then
      print*,'readFG: must run with root mpi task but myproc=',myproc
      call abort
      endif
    
      inquire(file=fnamfg,exist=lfile)

      if(.not.lfile) then
         print*,'readFG: NO FA FILE FOUND : ABORT '
         call abort
      end if

      if ( cmode(1:3) == 'BOG' ) lhydro=.TRUE.

      write(nout(myproc),*) 'readFG file: name ',fnamfg, ' unit ',lunfg,' mode='//cmode(1:3),' lhydro=',lhydro

      do_clear_cadre = .FALSE.
      lfainfo        = .FALSE.

      call openfa(lunfg,fnamfg,mgeom,key,knrec)

      fctime(1)=real(icad7(1),kind=jprb)
      fctime(2)=real(icad7(2),kind=jprb)
      fctime(3)=real(icad7(3),kind=jprb)
      fctime(4)=real(icad7(4),kind=jprb)
      fctime(5)=real(icad7(7),kind=jprb)

      write(nout(myproc),*) 'readFG: Number of Records in File: ',knrec

      write(nout(myproc),'(5(A,F6.1))') 'readFG: FG valid at year=',fctime(1),' month=',fctime(2),' day=',fctime(3),' hour=',fctime(4),' h+=',fctime(5) 

!      write(nout(myproc),*) 'readFG: Printing File key '
!      call print_gribkey('Try',key)

      write(nout(myproc),*) 'readFG: Printing File mgeom (original)'
      call print_geoinfo(mgeom)

      if ( mgeom%nlon /= nxmodez .or. (mgeom%nlon - mgeom%nlon_e) /= nxmod ) then
      print*,'readFG: geometry not expected 1 '
      print*,'mgeom%nlon ',mgeom%nlon
      print*,'mgeom%nlon - mgeom%nlon_e ',mgeom%nlon - mgeom%nlon_e 
      call abort 
      endif

      if ( mgeom%nlat /= nymodez .or. (mgeom%nlat - mgeom%nlat_e) /= nymod ) then
      print*,'readFG: geometry not expected'
      print*,'mgeom%nlat ',mgeom%nlat
      print*,'mgeom%nlat - mgeom%nlat_e ',mgeom%nlat - mgeom%nlat_e 
      call abort 
      endif

      if ( mgeom%nlev /= nlevmod ) then
      print*,'readFG: geometry not expected'
      print*,'mgeom%nlev ',mgeom%nlev,' nlevmod ',nlevmod
      call abort 
      endif

      write(nout(myproc),'(A,L)') 'readFG: do_spectral=',do_spectral 

      IF ( do_spectral ) THEN
      scale_spectral=.TRUE.
      call setup_spectral(mgeom) 
      ENDIF

      if ( mgeom%truncx /= nmsmax .OR. mgeom%truncy /= nsmax ) THEN
      print*,' Truncation not expected'
      print*,'mgeom%truncx ',mgeom%truncx
      print*,'mgeom%truncy ',mgeom%truncy
      call abort
      endif

      ibari=0
      ibari2=0
      call faitou(ierr,lunfg,.true.,fnamfg,'OLD',.true.,.true.,0,ibari,ibari2,'ALD')

      call lfinim(ierr,lunfg,0)         ! lower print level
      call lfimst(ierr,lunfg,0)         ! do not print stats

      CALL lficas(ierr,lunfg,startrec,ilen,ipos,.TRUE.)
      CALL lficap(ierr,lunfg,startrec,ilen,ipos,.FALSE.)

!
!! read-in Model fields
!

      call InitializeGlobalFields(lhydro)

      if ( allocated(hmfld_e) ) deallocate(hmfld_e)
      if ( allocated(spfld) ) deallocate(spfld)
      if ( allocated(wrk) ) deallocate(wrk)

      allocate(hmfld_e(mgeom%nlon,mgeom%nlat))
      allocate(spfld(nspec))
      allocate(wrk(nspec))

      if ( allocated(indexhydro) ) deallocate(indexhydro)
      if ( allocated(index2) ) deallocate(index2)
      if ( allocated(index)  ) deallocate(index)

      allocate(index2(4,nlevmod), index(2), indexhydro(5,nlevmod) )

 index=-1
 index2=-1
 indexhydro=-1

 CALL lfinfo(ierr,lunfg,startrec,ilen,ipos)

 RECORDS : DO 

 hmfld_e= 0._jprb
 spfld= 0._jprb

 call lficas(iret,lunfg,cname,ilen,ipos,.FALSE.)

 if ( ilen == 0 ) exit RECORDS

 call find_fa(cname,tab)

 call fanion(iret,lunfg,tab%cpar,tab%flev,tab%ctyp,lexists,lspectral,kngrib,knbits,kstron,puila) 

 IF (.not.lexists) cycle

 IF ( lspectral ) THEN
 call facile(iret,lunfg,tab%cpar,tab%flev,tab%ctyp,spfld,lspectral)

        if ( tab%par == 6 .and. tab%typ == 105 .and. tab%lev == 0 ) then
        call espareord(1,nspec,spfld,wrk,.TRUE.)
        call spg(wrk,nspec,hmfld_e,mgeom%nlon,mgeom%nlat)
        GMVPORO(:,:)=hmfld_e(:,:)
        index(1)=1
        endif

        if ( tab%par == 1 .and. tab%typ == 105 .and. tab%lev == 0 ) then
        call espareord(1,nspec,spfld,wrk,.TRUE. )
        call spg(wrk,nspec,hmfld_e,mgeom%nlon,mgeom%nlat)
        GMVPPS(:,:)=exp(hmfld_e(:,:))
        index(2)=1
        endif
 
        if ( tab%par == 11 .and. tab%typ == 109 ) then
        call espareord(1,nspec,spfld,wrk,.TRUE. )
        call spg(wrk,nspec,hmfld_e,mgeom%nlon,mgeom%nlat)
        GMVPTF5(:,:,tab%lev)=hmfld_e(:,:)
        index2(1,tab%lev)=1
        endif

        if ( tab%par == 33 .and. tab%typ == 109 ) then
        call espareord(1,nspec,spfld,wrk,.TRUE. )
        call spg(wrk,nspec,hmfld_e,mgeom%nlon,mgeom%nlat)
        GMVPUF5(:,:,tab%lev)=hmfld_e(:,:)
        index2(2,tab%lev)=1
        endif

        if ( tab%par == 34 .and. tab%typ == 109 ) then
        call espareord(1,nspec,spfld,wrk,.TRUE. )
        call spg(wrk,nspec,hmfld_e,mgeom%nlon,mgeom%nlat)
        GMVPVF5(:,:,tab%lev)=hmfld_e(:,:)
        index2(3,tab%lev)=1
        endif

        if ( tab%par == 51 .and. tab%typ == 109 ) then
        call espareord(1,nspec,spfld,wrk,.TRUE. )
        call spg(wrk,nspec,hmfld_e,mgeom%nlon,mgeom%nlat)
        GMVPQF5(:,:,tab%lev)=hmfld_e(:,:)
        index2(4,tab%lev)=1
        endif

        if ( tab%par == 213 .and. tab%typ == 109 ) then
        CALL espareord(1,nspec,spfld,wrk,.TRUE. )
        call spg(wrk,nspec,hmfld_e,mgeom%nlon,mgeom%nlat)
        GMVPVDF5(:,:,tab%lev)=hmfld_e(:,:)
        endif

        if ( tab%par == 212 .and. tab%typ == 109 ) then
        CALL espareord(1,nspec,spfld,wrk,.TRUE. )
        call spg(wrk,nspec,hmfld_e,mgeom%nlon,mgeom%nlat)
        GMVPPDF5(:,:,tab%lev)=hmfld_e(:,:)
        endif
 
 ELSE
 call facile(iret,lunfg,tab%cpar,tab%flev,tab%ctyp,hmfld_e,lspectral) 

        if ( tab%par == 6 .and. tab%typ == 105 .and. tab%lev == 0 ) then
        GMVPORO(:,:)=hmfld_e(:,:)
        index(1)=1
        endif

        if ( tab%par == 1 .and. tab%typ == 105 .and. tab%lev == 0 ) then
        GMVPPS(:,:)=exp(hmfld_e(:,:))
        index(2)=1
        endif

        if ( tab%par == 51 .and. tab%typ == 109 ) then
        GMVPQF5(:,:,tab%lev)=hmfld_e(:,:)
        index2(4,tab%lev)=1
        endif

    if ( tab%par == 76 .and. tab%typ == 109 .and. lhydro ) then
    GMVPCLWF5(:,:,tab%lev)=hmfld_e(:,:)
    where ( GMVPCLWF5(:,:,tab%lev) < epsilon(missing) ) GMVPCLWF5(:,:,tab%lev)=0.0_JPRB
    indexhydro(1,tab%lev)=1
    endif

    if ( tab%par == 58 .and. tab%typ == 109 .and. lhydro ) then
    GMVPCIWF5(:,:,tab%lev)=hmfld_e(:,:)
    where ( GMVPCIWF5(:,:,tab%lev) < epsilon(missing) ) GMVPCIWF5(:,:,tab%lev)=0.0_JPRB
    indexhydro(2,tab%lev)=1
    endif

!    if ( tab%par == 79 .and. tab%typ == 109 .and. lhydro ) then

    if ( tab%par == 184 .and. tab%typ == 109 .and. lhydro ) then
    GMVPSWF5(:,:,tab%lev)=hmfld_e(:,:)
    where ( GMVPSWF5(:,:,tab%lev) < epsilon(missing) ) GMVPSWF5(:,:,tab%lev)=0.0_JPRB
    indexhydro(3,tab%lev)=1
    endif

!    if ( tab%par == 62 .and. tab%typ == 109 .and. lhydro ) then

    if ( tab%par == 181 .and. tab%typ == 109 .and. lhydro ) then
    GMVPRWF5(:,:,tab%lev)=hmfld_e(:,:)
    where ( GMVPRWF5(:,:,tab%lev) < epsilon(missing) ) GMVPRWF5(:,:,tab%lev)=0.0_JPRB
    indexhydro(4,tab%lev)=1
    endif

    if ( tab%par == 201 .and. tab%typ == 109 .and. lhydro ) then
    GMVPGWF5(:,:,tab%lev)=hmfld_e(:,:)
    where ( GMVPGWF5(:,:,tab%lev) < epsilon(missing) ) GMVPGWF5(:,:,tab%lev)=0.0_JPRB
    indexhydro(5,tab%lev)=1
    endif
 
 ENDIF

 ENDDO RECORDS

 call fairme(ierr,lunfg,'CLOSE')

!
!! Diagnostics
!

 if ( any(index(:)< 0 ) .or. any(index2(:,:)< 0 ) ) then
 print*,'FA incomplete !!'
 call abort 
 endif

 if ( any(indexhydro(:,:)< 0 ) .and. lhydro ) then
 print*,'FA HYDRO incomplete !!'
 do jlev=1,nlevmod
 print*,(indexhydro(i,jlev),i=1,5)
 enddo 
 call abort 
 endif

 GMVPUF5o=GMVPUF5
 GMVPVF5o=GMVPVF5
 GMVPTF5o=GMVPTF5
 GMVPVDF5o=GMVPVDF5
 GMVPPDF5o=GMVPPDF5
 GMVPPSo=GMVPPS

 IF ( cmode(1:3) == 'BOG' ) THEN 

 if ( allocated(lmask) ) deallocate(lmask)
 allocate(lmask(mgeom%nlon,mgeom%nlat))

 hmfld_e=sum(GMVPRWF5,dim=3) + sum(GMVPGWF5,dim=3)

 lmask=.FALSE. 
 lmask(100:nxmodez-111,100:nymodez-111)=.TRUE.

 do i=1, nproc 
 loclist((i-1)*2+1:(i-1)*2+2)=maxloc(hmfld_e,lmask)
 i1=loclist((i-1)*2+1)
 i2=loclist((i-1)*2+2)
 lmask(i1-60:i1+60,i2-60:i2+60)=.FALSE.
 altdlist(i)=nint(GMVPORO(i1,i2))
 enddo

 deallocate(lmask)

! experiment EWGLAM 2017

 if ( nproc /= 2 ) then
 print*,'readFG: experiment EWGLAM 2017 nproc /= 2 '
 call abort
 endif

 do i=1, nproc
 i1=500
 if ( i == 1 ) i1=400
 loclist((i-1)*2+1)=i1
 loclist((i-1)*2+2)=i1
 altdlist(i)=nint(GMVPORO(i1,i2))
 enddo

 ENDIF

 deallocate(index,index2,indexhydro)
 deallocate(hmfld_e,spfld,wrk)
!
!!
!
        call InitializeLevels

        ahalf = glist%ahalf
        bhalf = glist%bhalf

        do k=0,nlevmod 
        write(nout(myproc),'(A,I2.2,2(A,E14.7))') 'readFG: k=',k,' ahalf=',ahalf(k),' bhalf=',bhalf(k)
        enddo

        call DefineFullLevels        

        do k=1,nlevmod
        write(nout(myproc),'(A,I2.2,2(A,E14.7))') 'readFG: k=',k,' afull=',afull(k),' bfull=',bfull(k)
        enddo

!
        return

  nlon=mgeom%nlon
  nlat=mgeom%nlat
  nlev=mgeom%nlev

 clab='FG:ORO'
 CALL Fnorm(GMVPORO(1:nlon,1:nlat),nlon*nlat,dum1,dum2,dum3,dum4,clab(1:6),.TRUE.)

 clab='FG:PS_'
 CALL Fnorm(GMVPPS(1:nlon,1:nlat),nlon*nlat,dum1,dum2,dum3,dum4,clab(1:6),.TRUE.)

 do k=1,nlev
 clab='FG:U'
 write(clab(5:6),'(I2.2)') k
 CALL Fnorm(GMVPUF5(:,:,k),nlon*nlat,dum1,dum2,dum3,dum4,clab(1:6),.TRUE.)
 enddo 

 do k=1,nlev
 clab='FG:V'
 write(clab(5:6),'(I2.2)') k
 CALL Fnorm(GMVPVF5(:,:,k),nlon*nlat,dum1,dum2,dum3,dum4,clab(1:6),.TRUE.)
 enddo

 do k=1,nlev
 clab='FG:T'
 write(clab(5:6),'(I2.2)') k
 CALL Fnorm(GMVPTF5(:,:,k),nlon*nlat,dum1,dum2,dum3,dum4,clab(1:6),.TRUE.)
 enddo

 do k=1,nlev
 clab='FGVD'
 write(clab(5:6),'(I2.2)') k
 CALL Fnorm(GMVPVDF5(:,:,k),nlon*nlat,dum1,dum2,dum3,dum4,clab(1:6),.TRUE.)
 enddo

    END SUBROUTINE readFG
