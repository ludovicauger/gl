SUBROUTINE setactivedb(cdname)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE yomdb
implicit none
INTERFACE
#include "abortdb.h"
END INTERFACE
character(len=*), intent(in) :: cdname
INTEGER(KIND=JPIM) :: j
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('SETACTIVEDB',0,ZHOOK_HANDLE)
if (NUMSIMDB > 0) then
  LOOP: do j=1,JPMAXSIMDB
    if (NHANDLEDB(j) > 0 .AND. COPENDB(j) == cdname) then
      NACTIVEDB = j
      CACTIVEDB = cdname
      exit LOOP
    endif
  enddo LOOP
else
  NACTIVEDB = 0
  CALL abortdb('SETACTIVEDB','Database "'//trim(cdname)//'" not opened',NUMSIMDB)
endif
IF (LHOOK) CALL DR_HOOK('SETACTIVEDB',1,ZHOOK_HANDLE)
END SUBROUTINE setactivedb
