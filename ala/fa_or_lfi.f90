SUBROUTINE fa_or_lfi(infile,klun)

 !
 ! Examine if a file is a fa or lfi file
 !

 USE glkind, ONLY: jpim,jprb
 USE namelist_control, ONLY : input_format

 IMPLICIT NONE

 ! Input
 CHARACTER(LEN=*), INTENT(IN   ) :: infile
 INTEGER(KIND=jpim),          INTENT(INOUT) :: klun

 ! Local

 INTEGER(KIND=jpim) :: iret,knrec,ipos,ilen
 
 !---------------------------------------------------
 
 CALL lfiouv(iret,klun,.TRUE.,TRIM(infile),'OLD',.FALSE.,.FALSE.,0,0,knrec)
 CALL lfinfo(iret,klun,'MASDEV',ilen,ipos)
 IF ( ilen == 0 ) THEN
    CALL lfinfo(iret,klun,'BUG',ilen,ipos)
 ENDIF
 CALL lfifer(iret,klun,' ')

 IF ( ilen > 0 ) THEN
         input_format = 'LFI'
         CALL ll(infile,klun)
 ELSE
         klun = 53
         input_format = 'FA'
         CALL fl(infile,klun,'ALD')
 ENDIF

 RETURN

END SUBROUTINE fa_or_lfi
