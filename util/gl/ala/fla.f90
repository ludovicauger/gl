SUBROUTINE fla(infile,klun,framework)


 !
 ! A simple FA list
 !
 ! Ulf Andrae, SMHI, 2005
 !


 USE glkind, ONLY: jpim,jprb
 USE cadre
 USE typez
 USE konstants
 USE griblist, ONLY : print_geo,glist,print_vlev,&
                      lgribprint,lmakemean,print_gribkey
 USE spectral
 USE fa_and_grib

 IMPLICIT NONE 

 ! Input
 CHARACTER(LEN=*), INTENT(IN   ) :: infile
 CHARACTER(LEN=*), INTENT(INOUT) :: framework
 INTEGER(KIND=jpim),          INTENT(INOUT) :: klun

 ! Local

 INTEGER(KIND=jpim) :: knrec          ! number of records in LFI file

 INTEGER(KIND=jpim) ilen,ipos,iret,i, &
         kngrib,knbits,kstron,&
         puila,ibari,ibari2

 CHARACTER(LEN=16) :: cname
 CHARACTER(LEN=100) :: txt = ' '

 TYPE(geometry) :: geo
 TYPE(gribkey)  :: key
 TYPE(trans)    :: t

 REAL(KIND=JPRB), ALLOCATABLE :: wrk(:),gpread(:)
 REAL(KIND=jprb), ALLOCATABLE :: gpwrk(:),wrk2(:),wrk3(:),wrk0(:)

 LOGICAL :: lexists,lspectral

 !---------------------------------------------------------------
 !klun = 53

 IF ( .NOT. lgribprint ) trans_printlev = 0

 !
 !      Open LFI file and set diagnostics
 !

 CALL openfa(klun,infile,glist%geo,key,knrec)
 geo = glist%geo

 !
 ! Decode the body
 !
 
 IF ( do_spectral ) CALL setup_spectral(geo)

 IF (.NOT.ALLOCATED(wrk))    ALLOCATE(wrk(nspec))
 IF (.NOT.ALLOCATED(wrk0))   ALLOCATE(wrk0(nspec))
 IF (.NOT.ALLOCATED(wrk2))   ALLOCATE(wrk2(nspec))
 IF (.NOT.ALLOCATED(wrk3))   ALLOCATE(wrk3(nspec))
 IF (.NOT.ALLOCATED(gpwrk))  ALLOCATE(gpwrk(geo%nlon*geo%nlat))
 IF (.NOT.ALLOCATED(gpread)) ALLOCATE(gpread(geo%nlon*geo%nlat))

 call faitou(iret,klun,.true.,infile,'OLD',.true.,.true.,0,ibari,ibari2,TRIM(framework))
 call lfinim(iret,klun,0)         ! lower print level
 call lfimst(iret,klun,0)         ! do not print stats

 IF (glist%allocated) DEALLOCATE(glist%key)
 ALLOCATE(glist%key(knrec-7))

 DO i=8,knrec

    CALL lficas(iret,klun,cname,ilen,ipos,.FALSE.) 

    key%name = TRIM(cname)

    CALL find_fa(cname,t)

    key%ggg = t%tab
    key%ppp = t%par
    key%ttt = t%typ
    if ( t%typ == 117 ) then
      key%lll = 100*t%lev
    else
      key%lll = t%lev
    endif
    key%tri = t%tri
    key%nnn = 0

    CALL fanion(iret,klun,t%cpar,t%flev,t%ctyp,lexists,lspectral, &
                kngrib,knbits,kstron,puila)

    IF ( knbits /= 0 ) THEN
       key%nobits = knbits
    ELSE
       key%nobits = 24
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
       key%fstd= SQRT( ABS(SUM(gpwrk*gpwrk)/FLOAT(geo%nlon*geo%nlat) - &
                      (SUM(gpwrk)/FLOAT(geo%nlon*geo%nlat))**2))
    ENDIF

    IF (lgribprint) THEN
       txt = key%name // '>'
       CALL print_gribkey(txt,key)
    ENDIF
    glist%key(i-7) = key

 ENDDO

 glist%nkey = knrec - 7 

 IF (lgribprint) THEN

    WRITE(6,*)
    IF (glist%geo%nlev > 2 ) CALL print_vlev(glist%geo%nlev+1,glist%ahalf,glist%bhalf)
    WRITE(6,*)
    WRITE(6,*)'Input geometry:'
    CALL print_geo(glist%geo)

 ENDIF

 trans_printlev = 1

 RETURN

END SUBROUTINE fla
