SUBROUTINE setactivedb(cdname, LDall)
USE PARKIND1  ,ONLY : JPIM     ,JPRD
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE yomdb
implicit none
#include "abortdb.intfb.h"
character(len=*), intent(in) :: cdname
logical, intent(in), OPTIONAL :: LDall
INTEGER(KIND=JPIM) :: j
logical :: LLall
REAL(KIND=JPRD) :: ZHOOK_HANDLE
#include "activedb.h"
#include "itdef.h"
IF (LHOOK) CALL DR_HOOK('SETACTIVEDB',0,ZHOOK_HANDLE)
LLall = .FALSE.
if (present(LDall)) LLall = LDall
if (NUMSIMDB > 0) then
  LOOP: do j=1,JPMAXSIMDB
    if (NHANDLEDB(j) > 0 .AND. COPENDB(j) == cdname) then
      if (LLall) then ! The following *activedb(:) MUST BE in lowercase !!!
        nactivedb(:) = j
        cactivedb(:) = cdname
      else
        NACTIVEDB = j      ! i.e. nactivedb(it) = j ; see ifs/common/activedb.h
        CACTIVEDB = cdname ! i.e. cactivedb(it) = cdname ; see   -"-
      endif
      exit LOOP
    endif
  enddo LOOP
else
  CALL abortdb('SETACTIVEDB','Database "'//trim(cdname)//'" not opened',NUMSIMDB)
endif
IF (LHOOK) CALL DR_HOOK('SETACTIVEDB',1,ZHOOK_HANDLE)

#include "activedb_undef.h"
#include "itdef_undef.h"

END SUBROUTINE setactivedb
