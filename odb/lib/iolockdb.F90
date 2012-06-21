SUBROUTINE iolockdb(konoff)
#include "tsmbkind.h"
USE odbshared, only : haveiolock
USE odbmp    , only : ODBMP_locking
implicit none
INTEGER_M, intent(in) :: konoff
INTEGER_M iret
if (haveiolock > 0 .or. konoff == -1) & 
  iret = ODBMP_locking(haveiolock, konoff)
END SUBROUTINE iolockdb
