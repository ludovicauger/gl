SUBROUTINE mgread(lunit,nlon,nlat,inkey,fld)

 !
 ! Read requested gribfield from a grib file
 !
 ! Ulf Andrae, SMHI, 2005
 ! 

 USE glkind, ONLY: jpim,jprb
 USE sections
 USE grib_api_list,         ONLY : grib_api_key,lmakemean
 USE namelist_control, ONLY : printlev,imisval,rmisval

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim),       INTENT(IN   ) :: lunit
 INTEGER(KIND=jpim),       INTENT(IN   ) :: nlon,nlat
 TYPE(grib_api_key), INTENT(INOUT) :: inkey
 REAL(KIND=jprb),          INTENT(OUT  ) :: fld(nlon,nlat)

 ! Local

 INTEGER(KIND=jpim) :: i,j,iret,word
 INTEGER(KIND=jpim) :: ilen,olen,grib(jpack)

 REAL(KIND=jprb)    :: tmp(nlon,nlat)

 !-------------------------------------

 !
 ! Check if this field is available in the gribfile
 !

 IF ( inkey%pos < 0 )  THEN

    CALL print_grib_api_key('Not found:',inkey)
    RETURN

 ENDIF

 !
 ! Find position in gribfile and read field
 !

 ilen = jpack * jpbyte

 CALL pbseek(lunit,inkey%pos,0,iret)
 CALL pbgrib(lunit,grib,ilen,olen,iret)

 isec3 = (/  0_jpim,imisval/)
 zsec3 = (/0.0_jprb,rmisval/)

 CALL gribex(isec0,isec1,isec2,zsec2,isec3,zsec3,isec4,      &
             fld,ilen,grib,olen,word,'D',iret)

 !
 ! If scanning mode is from NE to SW swap the field 
 ! to SW - NE orientation i.e. scanning mode 64
 !

 IF (isec2(11) == 0 ) THEN
    tmp = fld 

    DO j=1,nlat
       DO i=1,nlon
          fld(i,j) = tmp(i,nlat+1-j)
       ENDDO
    ENDDO

 ENDIF

 !
 ! Give some output if requested
 !
 IF (printlev > 0 ) CALL print_grib_api_key('Read:',inkey)

 IF (lmakemean ) THEN
    inkey%fmax = MAXVAL(fld)
    inkey%fmin = MINVAL(fld)
    inkey%fmen = SUM(fld)/FLOAT(nlon*nlat)
    inkey%fstd = SQRT( SUM(fld*fld)/FLOAT(nlon*nlat) - &
                      (SUM(fld)/FLOAT(nlon*nlat))**2 )
 ENDIF

 RETURN

END SUBROUTINE mgread
