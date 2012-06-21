SUBROUTINE update_links( &
 & cdsat, ipoolno, &
 & len_pred, len_slev, len_mlev, len_body) 

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE yomdb
USE odbshared, ONLY : UNDEFDB_actual

implicit none
INTERFACE
#include "getdb.h"
#include "putdb.h"
END INTERFACE

character(len=*), intent(in) :: cdsat
INTEGER(KIND=JPIM), intent(in) :: ipoolno, len_pred, len_slev, len_mlev, len_body
INTEGER(KIND=JPIM) :: iversion, info(0), iret
REAL(KIND=JPRB) :: zinfo(0)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('UPDATE_LINKS',0,ZHOOK_HANDLE)
iversion = 0
if (cdsat == 'atovs') iversion = 1

if (iversion > 0) then
  iret = 0
  CALL getdb('SATLINKS', iversion, iret, &
   & info, size(info), zinfo, size(zinfo), &
   & -1, -1, ipoolno, -1, -1, -1) 

  if (iret > 0) then
    if (iversion == 1) then
      CALL fill_links(iret, len_pred, MLNK_ATOVS2ATOVS_PRED)
    endif
  endif

  CALL putdb('SATLINKS', iversion, iret, &
   & info, size(info), zinfo, size(zinfo)) 
endif
IF (LHOOK) CALL DR_HOOK('UPDATE_LINKS',1,ZHOOK_HANDLE)

CONTAINS

SUBROUTINE fill_links(irows, len_block, iaddr)
implicit none
INTEGER(KIND=JPIM), intent(in) :: irows, len_block, iaddr(2)
INTEGER(KIND=JPIM) :: j
INTEGER(KIND=JPIM), parameter :: ioffset = 1
INTEGER(KIND=JPIM), parameter :: ilength = 2
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('FILL_LINKS',0,ZHOOK_HANDLE)
if (iaddr(ioffset) == UNDEFDB_actual .or. iaddr(ilength) == UNDEFDB_actual .AND. LHOOK) CALL DR_HOOK('FILL_LINKS',1,ZHOOK_HANDLE)
if (iaddr(ioffset) == UNDEFDB_actual .or. iaddr(ilength) == UNDEFDB_actual) return
if (len_block >= 0) then
  MOBSU(1:irows, iaddr(ilength)) = len_block
  do j=1,irows
    MOBSU(j, iaddr(ioffset)) = (j-1) * len_block
  enddo
else
  MOBSU(1:irows, iaddr(ilength)) = 0
  MOBSU(1:irows, iaddr(ioffset)) = 0
endif
IF (LHOOK) CALL DR_HOOK('FILL_LINKS',1,ZHOOK_HANDLE)

END SUBROUTINE fill_links

END SUBROUTINE update_links
