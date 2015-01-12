SUBROUTINE read_musc_atm_ascii(nlon,nlat,inkey,fld)

 !
 ! Fetch requested field from the musc_forcing field
 !
 ! Ulf Andrae, SMHI, 2014
 ! 

 USE glkind,   ONLY: jpim,jprb
 USE typez,    ONLY: gribkey
 USE griblist, ONLY: print_gribkey,soft_check_key_name,glist
 USE namelist_control, ONLY: printlev

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT(IN   ) :: nlon,nlat
 TYPE(gribkey),      INTENT(INOUT) :: inkey
 REAL(KIND=jprb),    INTENT(OUT  ) :: fld(nlon,nlat)

 ! Local
 INTEGER :: i
 CHARACTER(LEN=30) :: txt = ' '

 !-------------------------------------

 !
 ! Check if this field is available in the memory
 !

 CALL soft_check_key_name(inkey,glist%key,glist%nkey)

 IF ( inkey%pos < 0 )  THEN

    CALL print_gribkey('Not in memory:',inkey)
    RETURN

 ENDIF

 fld(:,:) = glist%key(inkey%pos)%fmen

 IF (printlev > 0 ) THEN
   txt = 'Fetch '
   IF ( inkey%name /= '#' ) txt = txt(1:6) // inkey%name // '>'
   CALL print_gribkey(txt,inkey)
 ENDIF

 RETURN

END SUBROUTINE read_musc_atm_ascii
