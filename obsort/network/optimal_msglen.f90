SUBROUTINE optimal_msglen(log_io, MAX_MSGLEN, proposed_len,old_len)


#include "tsmbkind.h"

IMPLICIT NONE


INTEGER_M, intent(in)    :: log_io, proposed_len
INTEGER_M, intent(inout) :: MAX_MSGLEN
INTEGER_M, intent(out)   :: old_len

! === END OF INTERFACE BLOCK ===
INTERFACE GLOBAL
#include "int_global.h"
END INTERFACE

INTEGER_M :: length(1)
#ifdef FUJITSU
INTEGER_M, save :: VPP_MBX_SIZE = 0
#endif

!-----------------------------------------------------------------------

old_len = MAX_MSGLEN

if (MAX_MSGLEN == -1) then
  length(1) = proposed_len

#ifdef FUJITSU
!--   Check for environment variable VPP_MBX_SIZE (but only once)
  if (VPP_MBX_SIZE == 0) then
    VPP_MBX_SIZE = 4194304 ! The default is 4MB
    CALL util_igetenv('VPP_MBX_SIZE',VPP_MBX_SIZE,VPP_MBX_SIZE)
  endif
  length(1) = min(length(1), VPP_MBX_SIZE)
#endif

  CALL global('MAX', log_io, length, size(length), -1)
  MAX_MSGLEN = length(1)

  write(log_io,*)'OPTIMAL_MSGLEN: New MAX_MSGLEN=',MAX_MSGLEN
endif

END SUBROUTINE optimal_msglen





