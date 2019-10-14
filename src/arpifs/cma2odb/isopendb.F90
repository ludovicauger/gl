FUNCTION isopendb(cdname)
!*** Returns index > 0, if database is already opened, otherwise = 0
USE PARKIND1  ,ONLY : JPIM     ,JPRD
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE yomdb
implicit none
character(len=*), intent(in) :: cdname
INTEGER(KIND=JPIM) :: isopendb, j, iactivedb
REAL(KIND=JPRD) :: ZHOOK_HANDLE
#include "activedb.h"
#include "itdef.h"
IF (LHOOK) CALL DR_HOOK('ISOPENDB',0,ZHOOK_HANDLE)
isopendb = 0
if (NUMSIMDB > 0) then
  iactivedb = NACTIVEDB
  if (iactivedb >= 1 .AND. iactivedb <= JPMAXSIMDB) then
    LOOP: do j=1,JPMAXSIMDB
      if (NHANDLEDB(j) > 0 .AND. COPENDB(j) == cdname) then
        isopendb = j
        exit LOOP
      endif
    enddo LOOP
  endif
endif
IF (LHOOK) CALL DR_HOOK('ISOPENDB',1,ZHOOK_HANDLE)

#include "activedb_undef.h"
#include "itdef_undef.h"

END FUNCTION isopendb
