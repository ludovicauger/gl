SUBROUTINE fread(fid,nlon,nlat,inkey,fld)

 !
 ! Read a field from a fa file
 ! There are two ways of reading a field :
 !
 ! - Set inkey%faname = '#' to use the grib parameters
 !   inkey%shortname : parameter
 !   inkey%level     : level
 !   inkey%levtype   : type
 !   inkey%tri       : time range indicator
 !
 ! - Set inkey%faname = 'SOME_FA_NAME' to use the aladin name
 ! 
 ! inkey%pos returns -1 if the fields was not found
 !
 ! Ulf Andrae, SMHI, 2005-2013
 !

 USE glkind,           ONLY : jpim,jprb
 USE cadre,            ONLY : xundef,issurfex
 USE konstants,        ONLY : eps
 USE typez,            ONLY : grib_api_key,trans
 USE glspectral,       ONLY : do_spectral,nspec, setup_spectral,spg,espareord
 USE grib_api_list,    ONLY : glist,lmakemean,print_grib_api_key
 USE fa_and_grib,      ONLY : find_fa,find_grb
 USE namelist_control, ONLY : printlev,rmisval,default_t2v

 IMPLICIT NONE 

 ! Input
 INTEGER(KIND=jpim), INTENT(IN   ) :: fid
 INTEGER(KIND=jpim), INTENT(INOUT) :: nlon,nlat
 TYPE(grib_api_key), INTENT(INOUT) :: inkey
 REAL(KIND=jprb),    INTENT(OUT  ) :: fld(nlon,nlat)

 ! Local

 INTEGER(KIND=jpim) iret,&
         kngrib,knbits,kstron,puila

 CHARACTER(len=30) :: txt

 REAL(KIND=JPRB), ALLOCATABLE :: wrk(:),wrk2(:)

 LOGICAL :: lexists,lspectral

 TYPE(trans) :: t

 !---------------------------------------------------------------

 IF ( inkey%faname == '#' ) THEN
    CALL find_grb(inkey,t,1)
    IF ( t%pid == -1 ) THEN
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

 inkey%t2v = default_t2v

 CALL find_fa(inkey%faname,t)

 IF ( inkey%faname /= '#' ) THEN
    inkey%gv      = 1
    inkey%t2v     = t%t2v
    inkey%pid     = t%pid
    inkey%level   = t%level
    inkey%levtype = t%levtype
    inkey%tri     = t%tri
 ENDIF

 CALL fanion(iret,glist(fid)%unit,t%cpar,t%flev,t%ctyp,lexists,lspectral, &
             kngrib,knbits,kstron,puila)
        
 IF (lspectral .AND. lexists) THEN

    IF ( do_spectral ) CALL setup_spectral(glist(fid)%geo)
    IF (.NOT.ALLOCATED(wrk)) ALLOCATE(wrk(nspec),wrk2(nspec))
    CALL facile(iret,glist(fid)%unit,t%cpar,t%flev,t%ctyp,wrk,lspectral)
    CALL espareord(1,nspec,wrk,wrk2,.TRUE. )
    CALL spg(wrk2,nspec,fld,nlon,nlat)
    inkey%nnn = 1
    inkey%pos = 0

 ELSEIF (lexists) THEN

    CALL facile(iret,glist(fid)%unit,t%cpar,t%flev,t%ctyp,fld,lspectral)
    inkey%nnn = 0
    inkey%pos = 0

 ELSE 

    WRITE(6,*)' Could not find :',TRIM(inkey%faname)
    inkey%pos = -1
    RETURN

 ENDIF

 ! Convert SURFEX missing values to rmisval
  IF ( issurfex ) THEN
    IF ( printlev > 1 ) WRITE(6,*)'SURFEX: Setting FANAME missing values: ', inkey%faname,xundef,rmisval
    WHERE( ABS(fld-xundef)<eps ) fld = rmisval
  ENDIF

 IF (lmakemean) &
 CALL calc_fld_stat(nlon,nlat,fld,rmisval,.TRUE., &
      inkey%fmin,inkey%fmen,inkey%fmax,inkey%fstd,inkey%nmiss)

 IF ( printlev > 0 ) THEN
    IF ( inkey%shortname == '#' .AND. inkey%pid < 1 ) THEN
      WRITE(6,*)'READ ',TRIM(inkey%faname)
    ELSE
      txt = 'READ '//inkey%faname//'>'
      CALL print_grib_api_key(txt,inkey)
    ENDIF
 ENDIF

 IF (ALLOCATED(wrk)) DEALLOCATE(wrk,wrk2)

 RETURN

END SUBROUTINE fread
