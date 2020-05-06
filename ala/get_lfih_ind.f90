SUBROUTINE get_lfih_ind(txt,i)

 !
 ! Find field in lfi header
 !
 ! Ulf Andrae, SMHI, 2011
 !

 USE lfi_header, ONLY : lfih

 IMPLICIT NONE
 
 ! Input
 CHARACTER(LEN=*), INTENT(IN ) :: txt
 INTEGER,          INTENT(OUT) :: i

 ! Local
 INTEGER          :: j
 
 !----------------------------------------------------------

 i = -1
 DO j=1,lfih%nc
   IF (TRIM(txt) == TRIM(lfih%conf(j)%txt)) THEN
     i = j
     EXIT
   ENDIF
 ENDDO

 RETURN

END SUBROUTINE get_lfih_ind
