SUBROUTINE fread(lunit,nlon,nlat,inkey,fld)

 !
 ! Read a field from a fa file
 ! There are two ways of reading a field :
 !
 ! - Set inkey%faname = '#' to use glkind, only: jpim,jprb
 ! - Set inkey%faname = '#' to use the grib parameters
 !   inkey%shortname : parameter
 !   inkey%level : level
 !   inkey%levtype : type
 !
 ! - Set inkey%faname = 'SOME_ALADIN_NAME' to use the aladin name
 ! 
 ! inkey%pos returns -1 if the fields was not found
 !
 ! Ulf Andrae, SMHI, 2005,2006
 !

 USE glkind, ONLY: jpim,jprb
 USE cadre
 USE typez
 USE konstants
 USE spectral
 USE grib_api_list
 USE fa_and_grib
 USE namelist_control, ONLY : printlev

 IMPLICIT NONE 

 ! Input
 INTEGER(KIND=jpim),       INTENT(IN   ) :: lunit
 INTEGER(KIND=jpim),       INTENT(INOUT) :: nlon,nlat
 TYPE(grib_api_key), INTENT(INOUT) :: inkey
 REAL(KIND=jprb),          INTENT(OUT  ) :: fld(nlon,nlat)

 ! Local

 INTEGER(KIND=jpim) iret,&
         kngrib,knbits,kstron,puila


 CHARACTER(len=30) :: txt

 REAL(KIND=JPRB) :: wrk(nspec),wrk2(nspec)

 LOGICAL :: lexists,lspectral

 TYPE(trans) :: t

 !---------------------------------------------------------------

 IF ( inkey%faname == '#' ) THEN
    CALL find_grb(inkey,t,1)
    IF ( t%shortname == '#' ) THEN
       CALL print_grib_api_key('No translation found for:',inkey)
       CALL abort
    ENDIF 
    inkey%faname = t%full_name 
 ENDIF

 IF ( inkey%faname == '#' .OR. TRIM(inkey%faname) == '' ) THEN
    WRITE(6,*)'No name to search for in fread '
    CALL print_grib_api_key('',inkey)
    CALL abort
 ENDIF

 inkey%t2v = 1

 CALL find_fa(inkey%faname,t)

 IF ( inkey%faname /= '#' ) THEN
    inkey%t2v = t%t2v
    inkey%shortname = t%shortname
    inkey%level = t%level
    inkey%levtype = t%levtype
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

    WRITE(6,*)' Could not find :',TRIM(inkey%faname)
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
    IF ( inkey%shortname == '#' ) THEN
      WRITE(6,*)' READ ',TRIM(inkey%faname)
    ELSE
      txt = 'READ '//inkey%faname//'>'
      CALL print_grib_api_key(txt,inkey)
    ENDIF
 ENDIF

 RETURN

END SUBROUTINE fread
