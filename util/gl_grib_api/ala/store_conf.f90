SUBROUTINE store_conf(cname,com,ilen,ii,zz)

 !
 ! Store SURFEX config information
 ! For the data fields we only store the
 ! name and the comment, indicated by ii=0
 !
 ! Ulf Andrae, SMHI, 2011-2017
 !

 USE glkind,     ONLY : jpim,jprb
 USE lfi_header, ONLY : lfih,maxconf
 USE grib_api_list,   ONLY : lgribinfo
 USE namelist_control, ONLY : input_format

 IMPLICIT NONE

 !Input
 CHARACTER(LEN=*),   INTENT(IN) :: cname
 CHARACTER(LEN=*),   INTENT(IN) :: com
 INTEGER(KIND=jpim), INTENT(IN) :: ilen,ii
 INTEGER(KIND=jprb), INTENT(IN) :: zz(ilen)

 INTEGER            :: ind,add,i
 CHARACTER(LEN=32)  :: ctmp

 !---------------------------------------------------------------

 ! Check the allocated limits
 IF ( lfih%nc == maxconf ) THEN
   WRITE(6,*)'Increase maxconf',lfih%nc
   CALL abort
 ENDIF

 ! Remove 'SFX.' from cname
 ind = INDEX(cname,'SFX.')
 add = 4
 IF ( ind == 0 ) THEN
  ind = INDEX(cname,'X00')
 ENDIF
 IF ( ind == 0 ) ind = 1 - add
 ctmp = TRIM(cname(ind+add:))

 ! Check if the config exists
 DO i=1,lfih%nc
  IF ( TRIM(lfih%conf(i)%txt) == TRIM(ctmp) ) THEN
    IF ( ASSOCIATED(lfih%conf(i)%val) ) RETURN
  ENDIF
 ENDDO

 ! Add a new configuration
 lfih%nc = lfih%nc + 1 
 lfih%conf(lfih%nc)%txt=TRIM(ctmp)
 lfih%conf(lfih%nc)%com=TRIM(com)
 IF ( ii == 0 ) THEN
   ALLOCATE(lfih%conf(lfih%nc)%val(0))
 ELSE
   ALLOCATE(lfih%conf(lfih%nc)%val(ilen-ii+1))
   lfih%conf(lfih%nc)%val=zz(ii:ilen)
 ENDIF
 lfih%conf(lfih%nc)%is_written = .FALSE.

 RETURN

END SUBROUTINE store_conf
