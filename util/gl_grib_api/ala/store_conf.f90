SUBROUTINE store_conf(cname,com,ilen,ii,zz)

 !
 ! Store lfi config information
 ! For the data fields we only store the
 ! name and the comment, indicated by ii=0
 !
 ! Ulf Andrae, SMHI, 2011
 !

 USE glkind,        ONLY : jpim,jprb
 USE lfi_header,    ONLY : lfih,maxconf
 USE grib_api_list, ONLY : lgribinfo

 IMPLICIT NONE

 !Input
 CHARACTER(LEN=*)   :: cname
 CHARACTER(LEN=*)   :: com
 INTEGER(KIND=jpim) :: ilen,ii
 INTEGER(KIND=jprb) :: zz(ilen)

 ! Check the allocated limits
 IF ( lfih%nc == maxconf ) THEN
   WRITE(6,*)'Increase maxconf',lfih%nc
   CALL abort
 ENDIF

 ! Add a new configuration
 lfih%nc = lfih%nc + 1 
 lfih%conf(lfih%nc)%txt=TRIM(cname)
 lfih%conf(lfih%nc)%com=TRIM(com)
 IF ( ii == 0 ) THEN
   ALLOCATE(lfih%conf(lfih%nc)%val(0))
 ELSE
   ALLOCATE(lfih%conf(lfih%nc)%val(ilen-ii+1))
   lfih%conf(lfih%nc)%val=zz(ii:ilen)
 ENDIF

 IF (lgribinfo ) WRITE(6,*)'Store ',TRIM(cname),' | ',TRIM(com),lfih%conf(lfih%nc)%val

 RETURN

END SUBROUTINE store_conf
