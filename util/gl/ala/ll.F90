SUBROUTINE ll(infile,klun)

 !
 ! A simple lfi list
 !
 ! Ulf Andrae, SMHI, 2006
 !

 USE glkind, ONLY: jpim,jprb
 USE typez
 USE namelist_control, ONLY : printlev

 IMPLICIT NONE 

 ! Input
 CHARACTER(LEN=*), INTENT(IN   ):: infile
 INTEGER(KIND=jpim),          INTENT(INOUT) :: klun

 ! Local

 INTEGER(KIND=jpim) :: knrec          ! number of records in LFI file

 TYPE(geometry) :: geo
 TYPE(gribkey)  :: key

 !---------------------------------------------------------------
 klun = 53

 !
 !      Open LFI file and set diagnostics
 !

 CALL openlfi(klun,infile,geo,key,knrec)

 RETURN

END SUBROUTINE ll
