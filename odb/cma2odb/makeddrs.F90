SUBROUTINE makeddrs(KPOOLNO, KDDR, PDDR)

#include "tsmbkind.h"

USE yomdb
USE YOMCMDDR
USE odb_module

implicit none
INTERFACE
#include "getactivedb.h"
#include "getatdb.h"
#include "putatdb.h"
END INTERFACE

INTEGER_M, intent(in) :: KPOOLNO, KDDR
REAL_B, intent(in) :: PDDR(KDDR)
INTEGER_M :: info(2), J, IOFF
INTEGER_M :: iret, ihandle

#include "openmp_obs.h"

!-- DDRs --
IF (KDDR == NLENCD1 + NLENCD2) THEN
  ihandle = getactivedb()
  iret = ODB_remove(ihandle, '@ddrs', poolno=KPOOLNO)
  INFO(1) = KDDR
  INFO(2) = KPOOLNO
  CALL GETATDB('@DDRS', -1, INFO, 2)
  IOFF = 0
  DO J=1,NLENCD1
    ROBDDR(IOFF+J,MDB_DDRNO_AT_DDRS) = 1
    ROBDDR(IOFF+J,MDB_WORDNO_AT_DDRS) = J
  ENDDO
  IOFF = NLENCD1
  DO J=1,NLENCD2
    ROBDDR(IOFF+J,MDB_DDRNO_AT_DDRS) = 2
    ROBDDR(IOFF+J,MDB_WORDNO_AT_DDRS) = J
  ENDDO
  ROBDDR(1:KDDR,MDB_BULKDATA_AT_DDRS) = PDDR(1:KDDR)
  if (L_canari) ROBDDR(NCD1TSL_NUMSLOTS ,MDB_BULKDATA_AT_DDRS) = 1
  CALL PUTATDB('@DDRS', -1, INFO, 2)
ENDIF

END SUBROUTINE makeddrs
