SUBROUTINE closedb(ldsave)
#include "tsmbkind.h"
USE odbmp, only : ODBMP_myproc
USE yomdb
USE odb, only : ODB_close
USE yomlun, only : NULOUT
implicit none
logical         , intent(in)    :: ldsave
INTEGER_M :: j, iret, ihandle
INTEGER_M,external :: getactivedb
!ss: removed!$OMP SINGLE
ihandle = getactivedb()
iret = ODB_close(ihandle, save=ldsave)
NHANDLEDB(NACTIVEDB) = 0
NACTIVEDB = 0
NUMSIMDB = NUMSIMDB - 1
LOOP: do j=1,JPMAXSIMDB
  if (NHANDLEDB(j) > 0) then
    NACTIVEDB = j
    exit LOOP
  endif
enddo LOOP
!xx if (ODBMP_myproc == 1) CALL ctxprint(1, 'In CLOSEDB', CACTIVEDB)
if (NULOUT == 20) call flush(NULOUT)
!ss: removed!$OMP END SINGLE
END SUBROUTINE closedb
