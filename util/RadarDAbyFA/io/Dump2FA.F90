SUBROUTINE Dump2FA

 ! Modules

 USE glkind, ONLY: jpim,jprb
 USE typez
 USE spectral
 USE cadre
 USE griblist 
 USE fa_and_grib

 use mod_domain, only : nlevmod, GMVPUF5, GMVPUF5o, GMVPVF5, GMVPVF5o, GMVPTF5, GMVPQF5, GMVPCLWF5, GMVPCIWF5, GMVPRWF5, GMVPSWF5, GMVPGWF5
 use mod_luio, only : fa1file, fa2file, fa1unit, fa2unit 
 use mod_mpi, only : myproc, mytask
 use mod_nml, only : initNH, lupsclFA, lhydro
 use mod_fldalgn, only : nfields2drag

 IMPLICIT NONE

! baseline FA -> fa1file, new FA -> fa2file 
!

 integer(kind=jpim) :: fa1nrec

 TYPE (gribkey)  :: fa1key
 TYPE (geometry) :: fa1geo
 TYPE (trans)    :: t

 INTEGER(KIND=jpim) :: iret,inrec
 INTEGER(KIND=jpim) :: ierr,ndumm,ndumm2

 REAL(KIND=JPRB), ALLOCATABLE :: wrk(:),spfld(:)

 INTEGER(KIND=jpim) ilen,ipos,i,&
         kngrib,knbits,kstron,&
         puila

 LOGICAL :: lexists,lspectral
 CHARACTER(len=16) :: cname, startrec

 REAL(kind=jprb), allocatable :: hmfld_e(:,:)

 integer :: nlon, nlat
 integer(kind=jpim) :: indexuv(2,nlevmod), indexhydro(7,nlevmod), indexnh(3,nlevmod)

 integer(kind=jpim) :: upsclFA, nfldprcss

 INTEGER(KIND=JPIB), ALLOCATABLE :: ccicad1(:),ccicad3(:), &
                                    ccicad6(:),ccicad7(:), &
                                    ccicad8(:)
    REAL(KIND=JPRB), ALLOCATABLE :: cczcad2(:), &
                                    cczcad4(:),cczcad5(:)

 ! ----------------------------------------------------------------

 ! Open FA1 ( reads header (cadre) and get_cadre -> geo + key and clear_cadre ! )

      if ( mytask /= 0 ) then
      print*,'Dump2FA: must run with root mpi task. This is task=',mytask
      CALL abort
      endif

 upsclFA=0
 if ( lupsclFA ) upsclFA=1

 write(*,*) 'This Dump2FA file: running for: fa1file=',fa1file,' fa2file=',fa2file 
 write(*,*) 'This Dump2FA file: running with options : upsclFA=',upsclFA,' initNH=',initNH,' lhydro=',lhydro,' nfields2drag=',nfields2drag
 
 do_clear_cadre = .FALSE.
 lfainfo        = .FALSE.

 CALL openfa(fa1unit,fa1file,fa1geo,fa1key,fa1nrec)

 write(*,*) 'Dump2FA: Number of records in FA1 ',fa1nrec

! copy cadre
 if ( .not.allocated(icad1) ) then
 print*,'cadre not allocated '
 stop
 endif

 allocate(ccicad1(size(icad1)))
 ccicad1=icad1

 allocate(cczcad2(size(zcad2)))
 cczcad2=zcad2

 allocate(ccicad3(size(icad3)))
 ccicad3=icad3

 allocate(cczcad4(size(zcad4)))
 cczcad4=zcad4

 allocate(cczcad5(size(zcad5)))
 cczcad5=zcad5

 allocate(ccicad6(size(icad6)))
 ccicad6=icad6

 allocate(ccicad7(size(icad7)))
 ccicad7=icad7

#ifdef V40
 if ( .not.allocated(icad8) ) then
 print*,'cadre icad8 not allocated '
 stop
 endif

 allocate(ccicad8(size(icad8)))
 ccicad8=icad8
#endif

  
 CALL print_geoinfo(fa1geo)

 write(*,*) 'Dump2FA: do_spectral ',do_spectral

 IF ( ( fa1geo%nlon_e /= 0 .OR. fa1geo%nlat_e /= 0 ) .AND.  do_spectral ) THEN
 scale_spectral=.TRUE.
 CALL setup_spectral(fa1geo)
 ENDIF

 CALL faitou(ierr,fa1unit,.true.,TRIM(fa1file),'OLD',.true.,.true.,0,ndumm,ndumm2,'ALD') 
 CALL lfinim(ierr,fa1unit,0)      ! lower print level
 CALL lfimst(ierr,fa1unit,0)      ! do not print stats

 CALL lficas(ierr,fa1unit,startrec,ilen,ipos,.TRUE.)
 CALL lficap(ierr,fa1unit,startrec,ilen,ipos,.FALSE.)
 
 IF (.NOT.ALLOCATED(wrk))    ALLOCATE(wrk(nspec))
 IF (.NOT.ALLOCATED(spfld))   ALLOCATE(spfld(nspec))

 nlon=fa1geo%nlon
 nlat=fa1geo%nlat

 IF (.NOT.ALLOCATED(hmfld_e)) ALLOCATE(hmfld_e(nlon,nlat))

 ! Open FA2
 inrec=fa1nrec
 CALL faitou(iret,fa2unit,.true.,TRIM(fa2file),'UNKNOWN',.true.,.true.,0,inrec,ndumm,'ALD')
 IF (iret /= 0 ) THEN
    write(*,*)'Dump2FA: Could not open ',TRIM(fa2file),iret
    CALL abort 
 ENDIF

 !
 ! Set fa header
 !
 ! most of the info is taken over from geo
 !
 ! glist%ahalf(:) glist%bhalf must be allocated
 !
 ! time and date :
 ! icad7=(/key%yy,key%mm,key%dd,key%hh,0,1,key%ff,0,10,key%ff,0/)
 !

 IF (.NOT. ASSOCIATED(glist%ahalf) .OR. .NOT. ASSOCIATED(glist%bhalf)) THEN

    IF (ASSOCIATED(glist%afull) .AND. ASSOCIATED(glist%bfull)) THEN
       ALLOCATE(glist%ahalf(fa1geo%nlev + 1))
       ALLOCATE(glist%bhalf(fa1geo%nlev + 1))
       glist%ahalf(fa1geo%nlev+1) = 0._jprb
       glist%bhalf(fa1geo%nlev+1) = 1._jprb
       DO i=fa1geo%nlev,1,-1
          glist%ahalf(i) = 2._jprb * glist%afull(i) - glist%ahalf(i+1)
          glist%bhalf(i) = 2._jprb * glist%bfull(i) - glist%bhalf(i+1)
       ENDDO
    ELSE
       write(*,*)'No vertical levels given'
       CALL abort 
    ENDIF

 ENDIF

 ! populate the header

 WRITE(*,*) 'Dump2FA: Populating Header of ',TRIM(fa2file)

 CALL set_cadre(fa1geo,fa1key)

 ! Write header

 CALL lfiecr(iret,fa2unit,'CADRE-DIMENSIONS',ccicad1,SIZE(ccicad1))
 CALL lfiecr(iret,fa2unit,'CADRE-FRANKSCHMI',cczcad2,SIZE(cczcad2))
 CALL lfiecr(iret,fa2unit,'CADRE-REDPOINPOL',ccicad3,SIZE(ccicad3))
 CALL lfiecr(iret,fa2unit,'CADRE-SINLATITUD',cczcad4,SIZE(cczcad4))
 CALL lfiecr(iret,fa2unit,'CADRE-FOCOHYBRID',cczcad5,SIZE(cczcad5))
 CALL lfiecr(iret,fa2unit,'ALD             ',ccicad6,SIZE(ccicad6))
 CALL lfiecr(iret,fa2unit,'DATE-DES-DONNEES',ccicad7,SIZE(ccicad7))
#ifdef V40
 CALL lfiecr(iret,fa2unit,'DATX-DES-DONNEES',ccicad8,SIZE(ccicad8))
#endif

 CALL fairme(ierr,fa2unit,'KEEP')

 CALL faitou(iret,fa2unit,.true.,TRIM(fa2file),'OLD',.true.,.true.,0,inrec,ndumm,'ALD')

 !
 ! read out and transfer body records in FA1
 !

 WRITE(*,*) 'Dump2FA: Populating Records of ',TRIM(fa2file)

 indexuv=-1
 indexhydro=-1
 indexnh=-1
 nfldprcss=0

 CALL lfinfo(ierr,fa1unit,startrec,ilen,ipos)

 RECORDS : DO 

      wrk = 0._jprb
      spfld = 0._jprb
      hmfld_e = 0._jprb
 
 CALL lficas(iret,fa1unit,cname,ilen,ipos,.FALSE.)

 if ( ilen == 0 ) exit RECORDS

 CALL find_fa(cname,t)

 CALL fanion(iret,fa1unit,t%cpar,t%flev,t%ctyp,lexists,lspectral,kngrib,knbits,kstron,puila) 

 if ( .not. lexists ) cycle
 
 if ( lspectral ) then

 CALL facile(iret,fa1unit,t%cpar,t%flev,t%ctyp,spfld,lspectral)
 
    	if ( t%par == 33 .and. t%typ == 109 ) then
        indexuv(1,t%lev)=upsclFA
        if ( upsclFA == 0 ) then
        write(*,*) 'Dump2FA: '//TRIM(cname)//' ',t%par,t%typ,t%lev,' Processed. upsclFA=',upsclFA

! this was a temporal modification to have increments on file for GF test
!        hmfld_e(:,:)=GMVPUF5(:,:,t%lev)-GMVPUF5o(:,:,t%lev)

        hmfld_e(:,:)=GMVPUF5(:,:,t%lev)
        CALL gps(wrk,nspec,hmfld_e,nlon,nlat)
        CALL espareord(1,nspec,spfld,wrk,.FALSE.)
        nfldprcss=nfldprcss+1
        endif 
        endif

        if ( t%par == 34 .and. t%typ == 109 ) then
        indexuv(2,t%lev)=upsclFA
        if ( upsclFA == 0 ) then
    	write(*,*) 'Dump2FA: '//TRIM(cname)//' ',t%par,t%typ,t%lev,' Processed. upsclFA=',upsclFA
! idem
!        hmfld_e(:,:)=GMVPVF5(:,:,t%lev)-GMVPVF5o(:,:,t%lev)

        hmfld_e(:,:)=GMVPVF5(:,:,t%lev)
        CALL gps(wrk,nspec,hmfld_e,nlon,nlat)
        CALL espareord(1,nspec,spfld,wrk,.FALSE.)
        nfldprcss=nfldprcss+1
        endif
        endif

        if ( t%par == 11 .and. t%typ == 109 .and. lhydro ) then
        indexhydro(1,t%lev)=upsclFA
       	if ( upsclFA == 0 ) then
        write(*,*) 'Dump2FA: '//TRIM(cname)//' ',t%par,t%typ,t%lev,' Processed. upsclFA=',upsclFA
       	hmfld_e(:,:)=GMVPTF5(:,:,t%lev)
       	CALL gps(wrk,nspec,hmfld_e,nlon,nlat)
       	CALL espareord(1,nspec,spfld,wrk,.FALSE.)
        nfldprcss=nfldprcss+1
       	endif
        endif

! PD
        if ( t%par == 212 .and. t%typ == 109 .and. initNH == 1 ) then
        write(*,*) 'Dump2FA: '//TRIM(cname)//' ',t%par,t%typ,t%lev,' Processed. initNH=',initNH
        spfld=0.0E+00_JPRB
        indexnh(1,t%lev)=initNH
        nfldprcss=nfldprcss+1
        endif

! VD 
        if ( t%par == 213 .and. t%typ == 109 .and. initNH == 1 ) then
        write(*,*) 'Dump2FA: '//TRIM(cname)//' ',t%par,t%typ,t%lev,' Processed. initNH=',initNH
        spfld=0.0E+00_JPRB
        indexnh(2,t%lev)=initNH
        nfldprcss=nfldprcss+1
        endif
                 
 CALL faienc(iret,fa2unit,trim(t%cpar),t%flev,trim(t%ctyp),spfld,.TRUE.)

 else

 CALL facile(iret,fa1unit,t%cpar,t%flev,t%ctyp,hmfld_e,lspectral)

        if ( t%par == 51 .and. t%typ == 109 .and. lhydro ) then
        indexhydro(2,t%lev)=upsclFA
        if ( upsclFA == 0 ) then
    	write(*,*) 'Dump2FA: '//TRIM(cname)//' ',t%par,t%typ,t%lev,' Processed. upsclFA=',upsclFA
        hmfld_e(:,:)=GMVPQF5(:,:,t%lev)
        nfldprcss=nfldprcss+1
        endif
        endif

! TKE
        if ( t%par == 200 .and. t%typ == 109 .and. initNH == 1 ) then
!        write(*,*) 'Dump2FA: '//TRIM(cname)//' ',t%par,t%typ,t%lev,' Processed. initNH=',initNH
!        hmfld_e(:,:)=0.0E+00_JPRB
        indexnh(3,t%lev)=initNH
!        nfldprcss=nfldprcss+1
        endif

! CLW
        if ( t%par == 76 .and. t%typ == 109 .and. lhydro .and. nfields2drag > 3 ) then
        write(*,*) 'Dump2FA: '//TRIM(cname)//' ',t%par,t%typ,t%lev,' Processed'
        hmfld_e(:,:)=GMVPCLWF5(:,:,t%lev)
        indexhydro(3,t%lev)=0
        nfldprcss=nfldprcss+1
        endif
! CIW
        if ( t%par == 58 .and. t%typ == 109 .and. lhydro .and. nfields2drag > 3 ) then
        write(*,*) 'Dump2FA: '//TRIM(cname)//' ',t%par,t%typ,t%lev,' Processed'
        hmfld_e(:,:)=GMVPCIWF5(:,:,t%lev)
        indexhydro(4,t%lev)=0
        nfldprcss=nfldprcss+1
        endif
! RW
        if ( t%par == 181 .and. t%typ == 109 .and. lhydro .and. nfields2drag > 3 ) then
        write(*,*) 'Dump2FA: '//TRIM(cname)//' ',t%par,t%typ,t%lev,' Processed'
        hmfld_e(:,:)=GMVPRWF5(:,:,t%lev)
        indexhydro(5,t%lev)=0
        nfldprcss=nfldprcss+1
        endif
! GW
        if ( t%par == 201 .and. t%typ == 109 .and. lhydro .and. nfields2drag > 3 ) then
        write(*,*) 'Dump2FA: '//TRIM(cname)//' ',t%par,t%typ,t%lev,' Processed'
        hmfld_e(:,:)=GMVPGWF5(:,:,t%lev)
        indexhydro(6,t%lev)=0
        nfldprcss=nfldprcss+1
        endif
! SW
        if ( t%par == 184 .and. t%typ == 109 .and. lhydro .and. nfields2drag > 3 ) then
        write(*,*) 'Dump2FA: '//TRIM(cname)//' ',t%par,t%typ,t%lev,' Processed'
        hmfld_e(:,:)=GMVPSWF5(:,:,t%lev)
        indexhydro(7,t%lev)=0
        nfldprcss=nfldprcss+1
        endif

 CALL faienc(iret,fa2unit,trim(t%cpar),t%flev,trim(t%ctyp),hmfld_e,.FALSE.)

 endif 

 ENDDO RECORDS

! Check 

  if ( any(indexuv(:,:) /= upsclFA ) ) then
  CALL abort 
  endif

  if ( lhydro .and. ( any(indexhydro(1:2,:) /= upsclFA ) .or. ( nfields2drag > 3  .and. any(indexhydro(3:7,:) /= 0) ) ) ) then
  write (*,*) 'wrong indexhydro'
  CALL abort 
  endif  

  if ( initNH == 1 .and. any(indexnh(:,:) /= initNH) ) then
  write (*,*) 'wrong indexnh'
  CALL abort 
  endif

!
  write (*,*) 'Dump2FA: number_of_fields_processed=',nfldprcss

!

 deallocate (hmfld_e, spfld, wrk)

 CALL fairme(ierr,fa1unit,'CLOSE')
 CALL fairme(ierr,fa2unit,'KEEP')

END SUBROUTINE Dump2FA
