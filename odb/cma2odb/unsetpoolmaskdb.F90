SUBROUTINE unsetpoolmaskdb(khandle, kctxid)

#include "tsmbkind.h"

USE yomoml  ! Needed by the OpenMP
USE context

implicit none

INTEGER_M, intent(in) :: khandle, kctxid

#include "openmp_obs.h"

if (kctxid > 0) then
  if (ctx(kctxid,it)%needs_poolmask) CALL cODB_reset_poolmask(khandle, it)
else
  CALL cODB_reset_poolmask(khandle, it)
endif

END SUBROUTINE unsetpoolmaskdb
