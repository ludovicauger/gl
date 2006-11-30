SUBROUTINE fa_or_lfi(infile,klun)

 !
 ! Examine if a file is a fa or lfi file
 !

 USE namelist_control, ONLY : lread_lfi,lread_fa

 IMPLICIT NONE

 ! Input
 CHARACTER(LEN=*), INTENT(IN   ) :: infile
 INTEGER,          INTENT(INOUT) :: klun

 ! Local

 INTEGER :: iret,knrec,ipos,ilen
 
 !---------------------------------------------------
 
 CALL lfiouv(iret,klun,.TRUE.,TRIM(infile),'OLD',.FALSE.,.FALSE.,0,0,knrec)
 CALL lfinfo(iret,klun,'MASDEV',ilen,ipos)
 CALL lfifer(iret,klun,' ')

 IF ( ilen > 0 ) THEN
         lread_lfi = .TRUE.
         lread_fa  = .FALSE.
         CALL ll(infile,klun)
 ELSE
         lread_fa  = .TRUE.
         lread_lfi = .FALSE.
         CALL fl(infile,klun)
 ENDIF

 RETURN

END SUBROUTINE fa_or_lfi
