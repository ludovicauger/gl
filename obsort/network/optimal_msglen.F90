SUBROUTINE optimal_msglen(log_io, MAX_MSGLEN, proposed_len,old_len)


USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE MPL_MODULE
IMPLICIT NONE


INTEGER(KIND=JPIM), intent(in)    :: log_io, proposed_len
INTEGER(KIND=JPIM), intent(inout) :: MAX_MSGLEN
INTEGER(KIND=JPIM), intent(out)   :: old_len

! === END OF INTERFACE BLOCK ===

INTEGER(KIND=JPIM) :: length(1)
#ifdef VPP
INTEGER(KIND=JPIM), save :: VPP_MBX_SIZE = 0
#endif

!-----------------------------------------------------------------------

old_len = MAX_MSGLEN

if (MAX_MSGLEN == -1) then
  length(1) = proposed_len

#ifdef VPP
!--   Check for environment variable VPP_MBX_SIZE (but only once)
  if (VPP_MBX_SIZE == 0) then
    VPP_MBX_SIZE = 4194304 ! The default is 4MB
    CALL util_igetenv('VPP_MBX_SIZE',VPP_MBX_SIZE,VPP_MBX_SIZE)
  endif
  length(1) = min(length(1), VPP_MBX_SIZE)
#endif

  CALL MPL_ALLREDUCE(length, 'MAX')
  MAX_MSGLEN = length(1)

  write(log_io,*)'OPTIMAL_MSGLEN: New MAX_MSGLEN=',MAX_MSGLEN
endif

END SUBROUTINE optimal_msglen





