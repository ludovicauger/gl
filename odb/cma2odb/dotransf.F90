SUBROUTINE dotransf(LDfwd, KPOOLNO)

!-- LDfwd == .TRUE.  i.e. degrees to radians & right shift of statid
!            .FALSE. i.e. reverse above

#include "tsmbkind.h"

USE yomdb
USE YOMNUMC, ONLY  : RDEGREE, RADIANS
USE str, only : sadjustr, sadjustl

IMPLICIT NONE
INTERFACE
#include "getdb.h"
#include "create_statid.h"
#include "putdb.h"
END INTERFACE

INTEGER_M, intent(in) :: kpoolno
logical  , intent(in) :: LDfwd

INTEGER_M :: info(0), J, ident
INTEGER_M :: iversion, iret
REAL_B    :: zinfo(0)
character(len=8) :: CLstatid

!**   From radians to degrees & degrees to radians
REAL_B :: RAD2DEG, DEG2RAD, ZARG
DEG2RAD(ZARG) = RADIANS * ZARG
RAD2DEG(ZARG) = RDEGREE * ZARG

#include "openmp_obs.h"

iret = 0
iversion = 2
CALL GETDB('UPDATE_HDR', iversion, iret, &
           info, 0, ZINFO, 0, &
           MDIDB, MDIDB, kpoolno, MDIDB, MDIDB, MDIDB)

if (LDfwd) then

!-- Update (lat,lon) & statid : degrees -> radians & right shift of statid
!   Also, get ident@hdr in place

  do j=1,iret
    ROBHDR(j, MDBLAT) = DEG2RAD(ROBHDR(j, MDBLAT))
    ROBHDR(j, MDBLON) = DEG2RAD(ROBHDR(j, MDBLON))
  enddo

  do j=1,iret
    CLstatid = transfer(ROBHDR(j, MDBSID), CLstatid)
    CLstatid = sadjustr(CLstatid)
    ROBHDR(j, MDBSID) = transfer(CLstatid, ROBHDR(j, MDBSID))
    CALL create_statid(CLstatid, ident)
    ROBHDR(j,MDB_IDENT_AT_HDR) = ident
  enddo

else

!-- Reverse: Update (lat,lon) & statid : radians -> degrees & leftt shift of statid
!   Ignore ident@hdr

  do j=1,iret
    ROBHDR(j, MDBLAT) = RAD2DEG(ROBHDR(j, MDBLAT))
    ROBHDR(j, MDBLON) = RAD2DEG(ROBHDR(j, MDBLON))
  enddo

  do j=1,iret
    CLstatid = transfer(ROBHDR(j, MDBSID), CLstatid)
    CLstatid = sadjustl(CLstatid)
    ROBHDR(j, MDBSID) = transfer(CLstatid, ROBHDR(j, MDBSID))
  enddo

endif

CALL PUTDB('UPDATE_HDR', iversion, iret, &
           info, 0, ZINFO, 0)

END SUBROUTINE dotransf
