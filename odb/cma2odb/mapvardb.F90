SUBROUTINE mapvardb(kviews, cdname, ksize)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE yomdb
USE odbutil, only : ODB_getnames
USE odbmp, only : ODBMP_myproc
implicit none
INTERFACE
#include "getactivedb.h"
#include "mapdb.h"
END INTERFACE
INTEGER(KIND=JPIM), intent(in) :: kviews, ksize(kviews)
character(len=*), intent(in) :: cdname(kviews)
INTEGER(KIND=JPIM) :: j, jloop, iret, ihandle, ilen
character(len=128), allocatable :: clvar(:)
logical :: LLDBG
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MAPVARDB',0,ZHOOK_HANDLE)
ihandle = getactivedb()

LLDBG = L_debug
if (ODBMP_myproc > 1) L_debug = .false.

do jloop=1,kviews
  ilen = ksize(jloop)
  allocate(clvar(ilen))

  iret = ODB_getnames(ihandle, cdname(jloop), 'name', clvar)

  if (L_debug) then
    do j=1,ilen
      write(0,*) trim(clvar(j))//' => ',j
    enddo
  endif

  do j=1,ilen
    CALL mapdb(clvar(j), j)
  enddo

  deallocate(clvar)
enddo
L_debug = LLDBG
IF (LHOOK) CALL DR_HOOK('MAPVARDB',1,ZHOOK_HANDLE)

END SUBROUTINE mapvardb
