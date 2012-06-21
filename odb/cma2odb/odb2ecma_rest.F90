SUBROUTINE odb2ecma_rest(KPOOLNO,PDDR,KDDR)
#include "tsmbkind.h"
USE yomdb
USE YOMCMDDR, ONLY : NLENCD1, NLENCD2
IMPLICIT NONE
INTERFACE
#include "getatdb.h"
#include "abortdb.h"
#include "putatdb.h"
END INTERFACE
INTEGER_M, INTENT(IN)  :: KDDR, KPOOLNO
REAL_B,    INTENT(OUT) :: PDDR(KDDR)

INTEGER_M :: INFO(2)

#include "openmp_obs.h"

!-- DDRs --
IF (KDDR > 0) THEN
  INFO(1) = -1
  INFO(2) = KPOOLNO
  CALL GETATDB('@DDRS', -1, INFO, 2)
  IF (INFO(1) /= KDDR) THEN
    write(0,*)'*** ODB2ECMA_REST(DDRS): Expecting ',KDDR,' rows'
    CALL ABORTDB('ODB2ECMA','Invalid no. of "DDRS"-entries', INFO(1))
  ENDIF
  PDDR(1:KDDR) = ROBDDR(1:KDDR,MDB_BULKDATA_AT_DDRS) 
  INFO(1) = -1
  CALL PUTATDB('@DDRS', -1, INFO, 2)
ENDIF

END SUBROUTINE odb2ecma_rest
