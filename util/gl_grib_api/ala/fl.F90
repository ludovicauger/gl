SUBROUTINE fl(fid)

 !
 ! A simple FA list
 !
 ! Ulf Andrae, SMHI, 2005
 !

 USE glkind, ONLY: jpim,jprb
 USE cadre
 USE typez
 USE konstants
 USE grib_api_list, ONLY : glist,lgribprint,lmakemean
 USE spectral
 USE fa_and_grib

 IMPLICIT NONE 

 ! Input
 INTEGER(KIND=jpim), INTENT(IN) :: fid

 ! Local

 INTEGER(KIND=jpim) ilen,ipos,iret,i,          &
         kngrib,knbits,kstron,&
         puila,ibari,ibari2,knrec

 INTEGER,        POINTER :: klun

 CHARACTER(LEN=16 ) :: cname
 CHARACTER(LEN=100) :: txt = ' '

 TYPE(geometry), POINTER :: geo
 TYPE(grib_api_key)  :: key
 TYPE(trans)         :: t

 REAL(KIND=JPRB), ALLOCATABLE :: wrk(:),gpread(:)
 REAL(KIND=jprb), ALLOCATABLE :: gpwrk(:),wrk2(:),wrk3(:),wrk0(:)

 LOGICAL :: lexists,lspectral

 !---------------------------------------------------------------
 klun => glist(fid)%unit
 geo  => glist(fid)%geo

 IF ( .NOT. lgribprint ) trans_printlev = 0

 !
 !      Open LFI file and set diagnostics
 !

 CALL openfa(klun,glist(fid)%fname,geo,key,knrec)
 CALL get_cadre_vlev(fid)

 !
 ! Decode the body
 !
 
 IF ( ( geo%nlon_e /= 0 .OR. geo%nlat_e /= 0 ) .AND.  do_spectral ) CALL setup_spectral(geo)

 IF (.NOT.ALLOCATED(wrk))    ALLOCATE(wrk(nspec))
 IF (.NOT.ALLOCATED(wrk0))   ALLOCATE(wrk0(nspec))
 IF (.NOT.ALLOCATED(wrk2))   ALLOCATE(wrk2(nspec))
 IF (.NOT.ALLOCATED(wrk3))   ALLOCATE(wrk3(nspec))
 IF (.NOT.ALLOCATED(gpwrk))  ALLOCATE(gpwrk(geo%nlon*geo%nlat))
 IF (.NOT.ALLOCATED(gpread)) ALLOCATE(gpread(geo%nlon*geo%nlat))

 call faitou(iret,klun,.TRUE.,glist(fid)%fname,'OLD',.TRUE.,.TRUE.,0,ibari,ibari2,glist(fid)%framework)
 call lfinim(iret,klun,0)         ! lower print level
 call lfimst(iret,klun,0)         ! do not print stats

 IF (glist(fid)%allocated) DEALLOCATE(glist(fid)%key)
 ALLOCATE(glist(fid)%key(knrec-7))

 DO i=8,knrec

    CALL lficas(iret,klun,cname,ilen,ipos,.FALSE.) 

    key%faname = TRIM(cname)

    CALL find_fa(cname,t)

    key%t2v = t%t2v
    key%shortname = t%shortname
    key%levtype = t%levtype
    key%level = t%level
    key%nnn = 0

    CALL fanion(iret,klun,t%cpar,t%flev,t%ctyp,lexists,lspectral, &
                kngrib,knbits,kstron,puila)

    IF ( knbits /= 0 ) THEN
       key%nbit = knbits
    ELSE
       key%nbit = 24
    ENDIF


    IF( lspectral ) key%nnn = 1

    IF (lmakemean) THEN
       IF (lspectral .AND. lexists) THEN
          CALL facile(iret,klun,t%cpar,t%flev,t%ctyp,wrk,lspectral)
          wrk3=wrk
          CALL espareord(1,nspec,wrk3,wrk2,.TRUE. )
          CALL spg(wrk2,nspec,gpwrk,geo%nlon,geo%nlat)
       ELSE
          gpread = 0._jprb
          CALL facile(iret,klun,t%cpar,t%flev,t%ctyp,gpread,lspectral)
          gpwrk = gpread
       ENDIF

       key%fmin = MINVAL(gpwrk)
       key%fmax = MAXVAL(gpwrk)
       key%fmen = SUM(gpwrk)/FLOAT(geo%nlon*geo%nlat)
       key%fstd = SQRT( SUM(gpwrk*gpwrk)/FLOAT(geo%nlon*geo%nlat) - &
                       (SUM(gpwrk)/FLOAT(geo%nlon*geo%nlat))**2)
    ENDIF

    IF (lgribprint) THEN
       txt = key%faname // '>'
       CALL print_grib_api_key(txt,key)
    ENDIF
    glist(fid)%key(i-7) = key

 ENDDO

 glist(fid)%nkey = knrec - 7 

 IF (lgribprint) THEN

    WRITE(6,*)
    IF (glist(fid)%geo%nlev > 2 ) CALL print_vlev(geo%nlev+1,glist(fid)%ahalf,glist(fid)%bhalf)
    WRITE(6,*)
    WRITE(6,*)'Input geometry:'
    CALL print_geo(geo)

 ENDIF

 trans_printlev = 1

 RETURN

END SUBROUTINE fl
