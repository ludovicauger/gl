FUNCTION isopendb(cdname)
!*** Returns index > 0, if database is already opened, otherwise =0
#include "tsmbkind.h"
USE yomdb
implicit none
character(len=*), intent(in) :: cdname
INTEGER_M :: isopendb, j
isopendb = 0
if (NUMSIMDB > 0 .AND. NACTIVEDB >= 1 .AND. NACTIVEDB <= JPMAXSIMDB) then
  LOOP: do j=1,JPMAXSIMDB
    if (NHANDLEDB(j) > 0 .AND. COPENDB(j) == cdname) then
      isopendb = j
      exit LOOP
    endif
  enddo LOOP
endif
END FUNCTION isopendb
