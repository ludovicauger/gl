SUBROUTINE gread(lunit,nlon,nlat,inkey,fld)

 !
 ! Read requested gribfield from a grib file
 !
 ! Ulf Andrae, SMHI, 2005
 ! 

 USE glkind, ONLY: jpim,jprb
 USE sections
 USE griblist
 USE namelist_control, ONLY : printlev,imisval,rmisval

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim),       INTENT(IN   ) :: lunit
 INTEGER(KIND=jpim),       INTENT(IN   ) :: nlon,nlat
 TYPE(gribkey), INTENT(INOUT) :: inkey
 REAL(KIND=jprb),          INTENT(OUT  ) :: fld(nlon,nlat)

 ! Local

 INTEGER(KIND=jpim) :: i,j,iret,word
 INTEGER(KIND=jpim) :: ilen,olen,grib(jpack)

 REAL(KIND=jprb)    :: tmp(nlon,nlat)

 !-------------------------------------

 !
 ! Check if this field is available in the gribfile
 !

 CALL check_key(inkey,glist%key,glist%nkey)

 IF ( inkey%pos < 0 )  THEN

    CALL print_gribkey('Not found:',inkey)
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

 IF (lmakemean ) THEN
   CALL soft_check_key(inkey,glist%key,glist%nkey)
   CALL calc_fld_stat(nlon,                      &
                      nlat,                      &
                      fld,rmisval,               &
                      glist%key(inkey%pos)%fmin, &
                      glist%key(inkey%pos)%fmen, &
                      glist%key(inkey%pos)%fmax, &
                      glist%key(inkey%pos)%fstd,.TRUE.)
 ENDIF

 IF (printlev > 0 ) CALL print_gribkey('Read:',inkey)

 RETURN

END SUBROUTINE gread
