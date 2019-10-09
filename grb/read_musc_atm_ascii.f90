SUBROUTINE read_musc_atm_ascii(fid,nlon,nlat,inkey,fld)

 !
 ! Fetch requested field from the musc_forcing field
 !
 ! Ulf Andrae, SMHI, 2014
 ! 

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : grib_api_key
 USE grib_api_list,    ONLY : glist,soft_check_key_name,print_grib_api_key
 USE namelist_control, ONLY : printlev

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT(IN   ) :: fid,nlon,nlat
 TYPE(grib_api_key),      INTENT(INOUT) :: inkey
 REAL(KIND=jprb),    INTENT(OUT  ) :: fld(nlon,nlat)

 ! Local
 CHARACTER(LEN=30) :: txt = ' '

 !-------------------------------------

 !
 ! Check if this field is available in the memory
 !

 CALL soft_check_key_name(inkey,glist(fid)%key,glist(fid)%nkey)

 IF ( inkey%pos < 0 )  THEN

    CALL print_grib_api_key('Not in memory:',inkey)
    RETURN

 ENDIF

 fld(:,:) = glist(fid)%key(inkey%pos)%fmen

 IF (printlev > 0 ) THEN
   txt = 'Fetch '
   IF ( inkey%faname /= '#' ) txt = txt(1:6) // inkey%faname // '>'
   CALL print_grib_api_key(txt,inkey)
 ENDIF

 RETURN

END SUBROUTINE read_musc_atm_ascii
