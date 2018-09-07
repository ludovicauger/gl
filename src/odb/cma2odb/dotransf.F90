SUBROUTINE dotransf(LDfwd, KPOOLNO)

!-- LDfwd == .TRUE.  i.e. degrees to radians & right shift of statid
!            .FALSE. i.e. reverse above

USE PARKIND1  ,ONLY : JPIM, JPRB, JPRD
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE yomdb
USE YOMNUMC, ONLY  : RDEGREE, RADIANS
USE str, only : sadjustr, sadjustl, stransfer

IMPLICIT NONE
#include "getdb.h"
#include "create_statid.h"
#include "putdb.h"

INTEGER(KIND=JPIM), intent(in) :: kpoolno
logical  , intent(in) :: LDfwd

INTEGER(KIND=JPIM) :: info(0), J, ident
INTEGER(KIND=JPIM) :: iversion, iret
REAL(KIND=JPRB)    :: zinfo(0)
character(len=8) :: CLstatid

!**   From radians to degrees & degrees to radians
REAL(KIND=JPRD) :: RAD2DEG, DEG2RAD, ZARG
REAL(KIND=JPRB) :: ZHOOK_HANDLE
DEG2RAD(ZARG) = RADIANS * ZARG
RAD2DEG(ZARG) = RDEGREE * ZARG

#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('DOTRANSF',0,ZHOOK_HANDLE)
iret = 0
iversion = 2
CALL GETDB('UPDATE_HDR', iversion, iret, &
 & info, 0, ZINFO, 0, &
 & MDIDB, MDIDB, kpoolno, MDIDB, MDIDB, MDIDB) 

if (LDfwd) then

!-- Update (lat,lon) & statid : degrees -> radians & right shift of statid
!   Also, get ident@hdr in place

#ifndef BOM
! degs for BoM
  do j=1,iret
    ROBHDR(j, MDBLAT) = DEG2RAD(ROBHDR(j, MDBLAT))
    ROBHDR(j, MDBLON) = DEG2RAD(ROBHDR(j, MDBLON))
    
! For planar 2D obs Sean Healy 
!*AF done on the fly in mkglobstab    
!*AF    IF (ABS(ROBHDR(j,MDB_LIMB_AZIMUTH)) /= ABS(MDIDB)) &
!*AF    &ROBHDR(j, MDB_LIMB_AZIMUTH) = DEG2RAD(ROBHDR(j, MDB_LIMB_AZIMUTH))
      
  enddo
#endif

!*AF 04/03/2010 MDB_IDENT_AT_HDR (platform@hdr) is set in bufr2odb
!*AF we do not want to overwrite it here.
  do j=1,iret
    CLstatid = stransfer(ROBHDR(j, MDBSID), CLstatid)
    CLstatid = sadjustr(CLstatid)
    ROBHDR(j, MDBSID) = stransfer(CLstatid, ROBHDR(j, MDBSID))
!*AF    CALL create_statid(CLstatid, ident)
!*AF    ROBHDR(j,MDB_IDENT_AT_HDR) = ident
  enddo

else

!-- Reverse: Update (lat,lon) & statid : radians -> degrees & left shift of statid
!   Ignore ident@hdr

  do j=1,iret
    ROBHDR(j, MDBLAT) = RAD2DEG(ROBHDR(j, MDBLAT))
    ROBHDR(j, MDBLON) = RAD2DEG(ROBHDR(j, MDBLON))
  enddo

  do j=1,iret
    CLstatid = stransfer(ROBHDR(j, MDBSID), CLstatid)
    CLstatid = sadjustl(CLstatid)
    ROBHDR(j, MDBSID) = stransfer(CLstatid, ROBHDR(j, MDBSID))
  enddo

endif

CALL PUTDB('UPDATE_HDR', iversion, iret, &
 & info, 0, ZINFO, 0) 
IF (LHOOK) CALL DR_HOOK('DOTRANSF',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE dotransf
