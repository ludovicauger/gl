SUBROUTINE fread(lunit,nlon,nlat,inkey,fld)

 !
 ! Read a field from a fa file
 ! There are two ways of reading a field :
 !
 ! - Set inkey%name = '#' to use glkind, only: jpim,jprb
 ! - Set inkey%name = '#' to use the grib parameters
 !   inkey%ppp : parameter
 !   inkey%lll : level
 !   inkey%ttt : type
 !
 ! - Set inkey%name = 'SOME_ALADIN_NAME' to use the aladin name
 ! 
 ! inkey%pos returns -1 if the fields was not found
 !
 ! Ulf Andrae, SMHI, 2005,2006
 !

 USE glkind, ONLY: jpim,jprb
 USE cadre
 USE types
 USE constants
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

 INTEGER(KIND=jpim) iret,i,lev,	&
         kngrib,knbits,kstron,puila,ibari,ibari2


 CHARACTER(len=30) :: txt

 REAL(KIND=JPRB) :: wrk(nspec),wrk2(nspec),wrk3(nspec)

 LOGICAL :: lexists,lspectral

 TYPE(trans) :: t

 !---------------------------------------------------------------

 IF ( inkey%name == '#' ) THEN
    CALL find_grb(inkey,t,1)
    IF ( t%par == -1 ) THEN
       WRITE(6,*)'No name to search for in find_grb '
       CALL print_gribkey('',inkey)
       CALL abort
    ENDIF
    inkey%name = t%full_name 
 ENDIF

 IF ( inkey%name == '#' .OR. TRIM(inkey%name) == '' ) THEN
    WRITE(6,*)'No name to search for in fread '
    CALL print_gribkey('',inkey)
    CALL abort
 ENDIF

 inkey%ggg = 1

 CALL find_fa(inkey%name,t)

 IF ( inkey%name /= '#' ) THEN
    inkey%ppp = t%par
    inkey%lll = t%lev
    inkey%ttt = t%typ
 ENDIF

 CALL fanion(iret,lunit,t%cpar,t%flev,t%ctyp,lexists,lspectral, &
             kngrib,knbits,kstron,puila)
        
 IF (lspectral .AND. lexists) THEN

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

    CALL print_gribkey(' Could not find:',inkey)
    inkey%pos = -1
    RETURN

 ENDIF

 IF (lmakemean) THEN
    inkey%fmin = MINVAL(fld)
    inkey%fmax = MAXVAL(fld)
    inkey%fmen = SUM(fld) / FLOAT(nlon*nlat)
 ENDIF

 txt = 'READ '//inkey%name//'>'
 IF (printlev > 0 ) CALL print_gribkey(txt,inkey)

 RETURN

END SUBROUTINE fread
