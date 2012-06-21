SUBROUTINE unsetpoolmaskdb(khandle, kctxid)

#include "tsmbkind.h"

USE YOMDB
USE context

implicit none

INTEGER_M, intent(in) :: khandle, kctxid

#include "openmp_obs.h"

if (ctx(kctxid,it)%needs_poolmask) then
  CALL cODB_reset_poolmask(khandle)
endif
END SUBROUTINE unsetpoolmaskdb
