SUBROUTINE setpoolmaskdb(khandle, kctxid, kversion, &
                         cdlabel, kvlabel, &
                         ktslot, kobstype, kcodetype, ksensor, &
                         ksubtype, kbufrtype, ksatinst)

#include "tsmbkind.h"

USE yomoml  ! Needed by the OpenMP
USE context

implicit none
INTERFACE
#include "apply_poolmasking.h"
END INTERFACE

INTEGER_M, intent(in) :: khandle, kctxid, kversion, kvlabel
character(len=*), intent(in) :: cdlabel
INTEGER_M, intent(in) :: ktslot, kobstype, kcodetype, ksensor
INTEGER_M, intent(in) :: ksubtype, kbufrtype, ksatinst

INTEGER_M iversion

#include "openmp_obs.h"

iversion = -1 ! The default will just reset poolmasking

if (kctxid > 0) then
  if (ctx(kctxid,it)%needs_poolmask) iversion = kversion
endif

CALL apply_poolmasking(khandle, iversion, &
                       cdlabel, kvlabel, &
                       ktslot, kobstype, kcodetype, ksensor, &
                       ksubtype, kbufrtype, ksatinst)

END SUBROUTINE setpoolmaskdb
