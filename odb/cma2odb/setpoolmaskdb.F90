SUBROUTINE setpoolmaskdb(khandle, kctxid, kversion, &
                         ktslot, kobstype, kcodetype, ksensor, &
                         ksubtype, kbufrtype)

#include "tsmbkind.h"

USE YOMDB
USE odb_module
USE context

implicit none

INTEGER_M, intent(in) :: khandle, kctxid, kversion
INTEGER_M, intent(in) :: ktslot, kobstype, kcodetype, ksensor, ksubtype, kbufrtype

#include "openmp_obs.h"

if (ctx(kctxid,it)%needs_poolmask) then
  CALL apply_poolmasking(khandle, kversion, &
                         ktslot, kobstype, kcodetype, ksensor, &
                         ksubtype, kbufrtype)
else
  CALL cODB_reset_poolmask(khandle)
endif
END SUBROUTINE setpoolmaskdb
