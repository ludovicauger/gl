SUBROUTINE mread(nlon,nlat,inkey,fld)

 !
 ! Fetch requested field from the memory
 !
 ! Ulf Andrae, SMHI, 2012
 ! 

 USE glkind,   ONLY: jpim,jprb
 USE typez,    ONLY: gribkey
 USE griblist, ONLY: mem,check_key,print_gribkey,soft_check_key_name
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

 IF ( inkey%name == '#' ) THEN
   CALL check_key(inkey,mem%key,mem%nkey)
 ELSE
   CALL soft_check_key_name(inkey,mem%key,mem%nkey)
 ENDIF

 IF ( inkey%pos < 0 )  THEN

    CALL print_gribkey('Not in memory:',inkey)
    RETURN

 ENDIF

 IF (ASSOCIATED(mem%fl)) THEN
   i = mem%kl(inkey%pos)
   fld(:,:) = mem%fl(i)%fld(:,:,inkey%pos-mem%fl(i)%ks+1)
 ELSE
   fld(:,:) = mem%fld(:,:,inkey%pos)
 ENDIF


 IF (printlev > 0 ) THEN
   txt = 'Fetch '
   IF ( inkey%name /= '#' ) txt = txt(1:6) // inkey%name // '>'
   CALL print_gribkey(txt,inkey)
 ENDIF

 RETURN

END SUBROUTINE mread
