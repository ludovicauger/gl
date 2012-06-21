SUBROUTINE abortdb(cdroutine, cdmsg, kcode)
#include "tsmbkind.h"

USE odbmp, only : ODBMP_locking
USE odbshared , only : ODB_abort
implicit none
character(len=*), intent(in) :: cdroutine, cdmsg
INTEGER_M,        intent(in) :: kcode
INTEGER_M idlock, iret
idlock = 2
iret = ODBMP_locking(idlock, 1) ! Whoever comes here first will issue an abort
CALL prtarraydb(0)
CALL ODB_abort(cdroutine, cdmsg, kcode, really_abort=.TRUE.)
iret = ODBMP_locking(idlock, 0) ! Never actually released ...
END SUBROUTINE abortdb
