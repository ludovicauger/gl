      SUBROUTINE optimal_msglen(log_io, 
     $     MAX_MSGLEN, proposed_len,
     $     old_len)

      implicit none

      integer, intent(in)    :: log_io, proposed_len
      integer, intent(inout) :: MAX_MSGLEN
      integer, intent(out)   :: old_len
! === END OF INTERFACE BLOCK ===

      INTERFACE GLOBAL
#include "int_global.h"
      END INTERFACE

      integer length(1)
#ifdef FUJITSU
      integer, save :: VPP_MBX_SIZE = 0
#endif

c-----------------------------------------------------------------------

      old_len = MAX_MSGLEN

      if (MAX_MSGLEN == -1) then
         length(1) = proposed_len

#ifdef FUJITSU
c--   Check for environment variable VPP_MBX_SIZE (but only once)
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




