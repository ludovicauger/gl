SUBROUTINE fa_or_lfi(fid,infile)

 !
 ! Examine if a file is a fa or lfi file
 !

 USE glkind,           ONLY : jpim
 USE namelist_control, ONLY : input_format
 USE grib_api_list,    ONLY : glist

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim),INTENT(INOUT) :: fid
 CHARACTER(LEN=*), INTENT(IN    ) :: infile

 ! Local

 INTEGER(KIND=jpim) :: iret,knrec,ipos,ilen
 INTEGER, POINTER :: klun
 
 !---------------------------------------------------

 ! Allocate header
 CALL allocate_grib_api_head(fid)
 glist(fid)%fname = TRIM(infile)
 glist(fid)%unit  = 30+fid
 glist(fid)%framework = 'ALD'
 WRITE(glist(fid)%framework(4:5),'(I2.2)')glist(fid)%unit

 klun => glist(fid)%unit
 
 CALL lfiouv(iret,klun,.TRUE.,TRIM(infile),'OLD',.FALSE.,.FALSE.,0,0,knrec)
 CALL lfinfo(iret,klun,'MASDEV',ilen,ipos)
 IF ( ilen == 0 ) THEN
    CALL lfinfo(iret,klun,'BUG',ilen,ipos)
 ENDIF
 CALL lfifer(iret,klun,' ')

 IF ( ilen > 0 ) THEN
    input_format = 'LFI'
    CALL openlfi(fid)
 ELSE
    input_format = 'FA'
    CALL fl(fid)
 ENDIF

 RETURN

END SUBROUTINE fa_or_lfi
