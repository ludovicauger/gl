SUBROUTINE fread(lunit,nlon,nlat,inkey,fld)

 !
 ! Read a field from a fa file
 ! There are two ways of reading a field :
 !
 ! - Set inkey%name = '#' to use the grib parameters
 !   inkey%ppp : parameter
 !   inkey%lll : level
 !   inkey%ttt : type
 !   inkey%tri : time range indicator
 !
 ! - Set inkey%name = 'SOME_FA_NAME' to use the aladin name
 ! 
 ! inkey%pos returns -1 if the fields was not found
 !
 ! Ulf Andrae, SMHI, 2005,2006,2012,2013
 !

 USE glkind, ONLY: jpim,jprb
 USE cadre
 USE typez
 USE konstants
 USE spectral
 USE griblist
 USE fa_and_grib
 USE namelist_control, ONLY : printlev

 IMPLICIT NONE 

 ! Input
 INTEGER(KIND=jpim),       INTENT(IN   ) :: lunit
 INTEGER(KIND=jpim),       INTENT(INOUT) :: nlon,nlat
 TYPE(gribkey), INTENT(INOUT) :: inkey
 REAL(KIND=jprb),          INTENT(OUT  ) :: fld(nlon,nlat)

 ! Local

 INTEGER(KIND=jpim) iret,&
         kngrib,knbits,kstron,puila


 CHARACTER(len=30) :: txt

 REAL(KIND=JPRB), ALLOCATABLE :: wrk(:),wrk2(:)

 LOGICAL :: lexists,lspectral

 TYPE(trans) :: t

 !---------------------------------------------------------------

 IF ( inkey%name == '#' ) THEN
    CALL find_grb(inkey,t,1)
    IF ( t%par == -1 ) THEN
       CALL print_gribkey('No translation found for:',inkey)
       CALL abort
    ENDIF 
    inkey%name = t%full_name 
 ENDIF

 IF ( inkey%name == '#' .OR. TRIM(inkey%name) == '' ) THEN
    WRITE(6,*)'No name to search for in fread '
    CALL print_gribkey('',inkey)
    CALL abort
 ENDIF

 inkey%ggg = 253

 CALL find_fa(inkey%name,t)

 IF ( inkey%name /= '#' ) THEN
    inkey%ggg = t%tab
    inkey%ppp = t%par
    inkey%lll = t%lev
    inkey%ttt = t%typ
    inkey%tri = t%tri
 ENDIF

 CALL fanion(iret,lunit,t%cpar,t%flev,t%ctyp,lexists,lspectral, &
             kngrib,knbits,kstron,puila)
        
 IF (lspectral .AND. lexists) THEN

    IF ( do_spectral ) CALL setup_spectral(glist%geo)
    IF (.NOT.ALLOCATED(wrk)) ALLOCATE(wrk(nspec),wrk2(nspec))
    CALL facile(iret,lunit,t%cpar,t%flev,t%ctyp,wrk,lspectral)
    CALL espareord(1,nspec,wrk,wrk2,.TRUE. )
    CALL spg(wrk2,nspec,fld,nlon,nlat)
    inkey%nnn = 1
    inkey%pos = 0

 ELSEIF (lexists) THEN

    CALL facile(iret,lunit,t%cpar,t%flev,t%ctyp,fld,lspectral)
    inkey%nnn = 0
    inkey%pos = 0

 ELSE 

    WRITE(6,*)' Could not find :',TRIM(inkey%name)
    inkey%pos = -1
    RETURN

 ENDIF

 IF (lmakemean) THEN
    inkey%fmin = MINVAL(fld)
    inkey%fmax = MAXVAL(fld)
    inkey%fmen = SUM(fld) / FLOAT(nlon*nlat)
    inkey%fstd = sqrt( SUM(fld*fld) / FLOAT(nlon*nlat) - &
                      (SUM(fld) / FLOAT(nlon*nlat))**2)
 ENDIF

 IF ( printlev > 0 ) THEN
    IF ( inkey%ppp == 0 ) THEN
      WRITE(6,*)' READ ',TRIM(inkey%name)
    ELSE
      txt = 'READ '//inkey%name//'>'
      CALL print_gribkey(txt,inkey)
    ENDIF
 ENDIF

 IF (ALLOCATED(wrk)) DEALLOCATE(wrk,wrk2)

 RETURN

END SUBROUTINE fread
