SUBROUTINE copie_radsta(cdname_in,cdname_out,kpools,kpoolids)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCOCTP, only : NRADAR

USE odb_module
USE yomdb

implicit none
INTERFACE
#include "setactivedb.h"
#include "getdb.h"
#include "putdb.h"
#include "getatdb.h"
#include "putatdb.h"
END INTERFACE

character(len=*), intent(in) :: cdname_in,cdname_out
INTEGER(KIND=JPIM), intent(in) :: kpools,kpoolids(kpools)
INTEGER(KIND=JPIM) :: info(3), iret ,iretp
INTEGER(KIND=JPIM) :: jpool, jpoolid, nbrad
REAL(KIND=JPRB) :: zinfo(0)
REAL(KIND=JPRB), allocatable :: radsta(:,:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('COPIE_RADSTA',0,ZHOOK_HANDLE)

CALL setactivedb(cdname_in)
! recuperation des donnees radar
call getdb('POOLRAD',0,iret,info,0,zinfo,0,-1,-1,-1,-1,-1,-1)  ! allocate SATHDR
  if(iret == 0) then ! pas de radar
    IF (LHOOK) CALL DR_HOOK('COPIE_RADSTA',1,ZHOOK_HANDLE)
    return
  endif
  nbrad=iret
  allocate (radsta(nbrad,ubound(ROBHDR,2)+1))
  radsta=ROBHDR(1:nbrad,:)
call putdb('POOLRAD',0,iret,info,0,zinfo,0)

! ecriture radar-station
CALL setactivedb(cdname_out)
!CDIR SHORTLOOP
do jpool=1,kpools
  jpoolid = kpoolids(jpool)    
  info(1) = nbrad
  info(2) = jpoolid
  info(3) = NRADAR
  call getatdb('@SATHDR',-1,info,3)  ! allocate SATHDR
    SATHDR=radsta
  call putatdb('@SATHDR',-1,info,3)
enddo

IF (LHOOK) CALL DR_HOOK('COPIE_RADSTA',1,ZHOOK_HANDLE)

END SUBROUTINE copie_radsta

