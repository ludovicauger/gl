SUBROUTINE copie_radsta(cdname_in,cdname_out,kpools,kpoolids)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCOCTP, only : NRADAR

USE odb_module
USE yomdb

implicit none
INTERFACE
#include "getactivedb.h"
#include "getatdb.h"
#include "putatdb.h"
END INTERFACE

character(len=*), intent(in) :: cdname_in,cdname_out
INTEGER(KIND=JPIM), intent(in) :: kpools,kpoolids(kpools)
INTEGER(KIND=JPIM) :: info(3)
INTEGER(KIND=JPIM) :: jpool, jpoolid, nbrad
REAL(KIND=JPRB), allocatable :: radsta(:,:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('COPIE_RADSTA',0,ZHOOK_HANDLE)

CALL setactivedb(cdname_in)
info(1) = -1 
info(2) = 1 ! pool 
info(3) = NRADAR
call getatdb('@SATHDR',-1,info,3)  ! allocate SATHDR
allocate (radsta(ubound(SATHDR,1),ubound(SATHDR,2)+1))
nbrad=info(1)
radsta=SATHDR
info(1)=-1
call putatdb('@SATHDR',-1,info,3)

CALL setactivedb(cdname_out)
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
