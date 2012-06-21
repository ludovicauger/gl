SUBROUTINE mapvardb(kviews, cdname, ksize)
#include "tsmbkind.h"
USE yomdb
USE odbutil, only : ODB_getnames
USE odbmp, only : ODBMP_myproc
implicit none
INTERFACE
#include "getactivedb.h"
#include "mapdb.h"
END INTERFACE
INTEGER_M, intent(in) :: kviews, ksize(kviews)
character(len=*), intent(in) :: cdname(kviews)
INTEGER_M :: j, jloop, iret, ihandle, ilen
character(len=128), allocatable :: clvar(:)
logical LLDBG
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

END SUBROUTINE mapvardb
