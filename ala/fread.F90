SUBROUTINE fread(lunit,nlon,nlat,inkey,fld)

 !
 ! Read a field from a fa file
 ! There are two ways of reading a field :
 !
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

 USE parkind1, ONLY : jprb
 USE cadre
 USE types
 USE constants
 USE spectral
 USE griblist
 USE fa_and_grib
 USE namelist_control, ONLY : printlev

 IMPLICIT NONE 

 ! Input
 INTEGER,       INTENT(IN   ) :: lunit
 INTEGER,       INTENT(INOUT) :: nlon,nlat
 TYPE(gribkey), INTENT(INOUT) :: inkey
 REAL,          INTENT(OUT  ) :: fld(nlon,nlat)

 ! Local

 INTEGER iret,i,lev,	&
         kngrib,knbits,kstron,puila,ibari,ibari2


 CHARACTER(len=30) :: txt

 REAL(KIND=JPRB) :: wrk(nspec),gpread(nlon,nlat)
 REAL   :: wrk2(nspec),wrk3(nspec)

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
    wrk3=wrk
    CALL espareord(1,nspec,wrk3,wrk2,.TRUE. )
    CALL spg(wrk2,nspec,fld,nlon,nlat)
    inkey%nnn = 1
    inkey%pos = 0

 ELSEIF (lexists) THEN

    gpread = 0.
    CALL facile(iret,lunit,t%cpar,t%flev,t%ctyp,gpread,lspectral)
    fld = gpread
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
