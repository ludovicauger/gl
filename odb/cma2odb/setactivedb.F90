SUBROUTINE setactivedb(cdname)
#include "tsmbkind.h"
USE yomdb
implicit none
INTERFACE
#include "abortdb.h"
END INTERFACE
character(len=*), intent(in) :: cdname
INTEGER_M :: j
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
END SUBROUTINE setactivedb
