SUBROUTINE mread(nlon,nlat,inkey,fld)

 !
 ! Fetch requested field from the memory
 !
 ! Ulf Andrae, SMHI, 2012
 ! 

 USE glkind,           ONLY: jpim,jprb
 USE typez,            ONLY: grib_api_key, grib_api_head
 USE grib_api_list,    ONLY: glist,soft_check_key,soft_check_key_name, &
                             memid, print_grib_api_key
 USE namelist_control, ONLY: printlev

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT(IN   ) :: nlon,nlat
 TYPE(grib_api_key), INTENT(INOUT) :: inkey
 REAL(KIND=jprb),    INTENT(OUT  ) :: fld(nlon,nlat)

 ! Local
 INTEGER :: i
 CHARACTER(LEN=30) :: txt = ' '

 TYPE(grib_api_head), POINTER :: mem => NULL()
 !-------------------------------------

 mem => glist(memid)
 !
 ! Check if this field is available in the memory
 !

 IF ( inkey%faname == '#' ) THEN
   CALL check_key(inkey,mem%key,mem%nkey)
 ELSE
   CALL soft_check_key_name(inkey,mem%key,mem%nkey)
 ENDIF

 IF ( inkey%pos < 0 )  THEN

    CALL print_grib_api_key('Not in memory:',inkey)
    RETURN

 ENDIF

 IF (ASSOCIATED(mem%fl)) THEN
   i = mem%kl(inkey%pos)
   fld(:,:) = mem%fl(i)%fld(:,:,inkey%pos-mem%fl(i)%ks+1)
 ELSE
   fld(:,:) = mem%fld(:,:,inkey%pos)
 ENDIF

 IF (printlev > 0 ) THEN
   txt = 'FETCH:'
   IF ( inkey%faname /= '#' ) txt = txt(1:6) // inkey%faname // '>'
   CALL print_grib_api_key(txt,inkey)
 ENDIF

 NULLIFY(mem)

 RETURN

END SUBROUTINE mread
