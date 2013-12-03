SUBROUTINE copie_radsta(cdname_in,cdname_out,kpools,kpoolids)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCOCTP, only : NRADAR

USE odb_module
USE yomdb

implicit none
#include "setactivedb.h"
#include "getdb.h"
#include "putdb.h"
#include "getatdb.h"
#include "putatdb.h"

character(len=*), intent(in) :: cdname_in,cdname_out
INTEGER(KIND=JPIM), intent(in) :: kpools,kpoolids(kpools)
INTEGER(KIND=JPIM) :: info(3), iret ,iretp
INTEGER(KIND=JPIM) :: jpool, jpoolid, jj, jrad, nbrad
REAL(KIND=JPRB) :: zinfo(0)
REAL(KIND=JPRB), allocatable :: radsta(:,:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('COPIE_RADSTA',0,ZHOOK_HANDLE)

CALL setactivedb(cdname_in)
! recuperation des donnees radar - toutes les tables
call getdb('POOLRAD',0,iret,info,0,zinfo,0,-1,-1,-1,-1,-1,-1)  ! allocate ROBHDR
  if(iret == 0) then ! pas de radar
    IF (LHOOK) CALL DR_HOOK('COPIE_RADSTA',1,ZHOOK_HANDLE)
    return
  endif
  nbrad=iret
  allocate (radsta(nbrad,ubound(ROBHDR,2)+1))
  radsta=ROBHDR(1:nbrad,:)
call putdb('POOLRAD',0,iret,info,0,zinfo,0)

! ecriture radar-station commune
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

! mise a jour table sat / nouvelle table radar-station
CALL setactivedb(cdname_out)
info(:)=0; iret=0
call getdb('SATRAD',0,iret,info,0,zinfo,0,-1,-1,-1,-1,-1,-1)  ! allocate ROBHDR
do jj=1,iret
  do jrad=1,nbrad
    if (ROBHDR(jj,1) == radsta(jrad,2)) then
      ROBHDR(jj,2)=jrad-1
    endif
  enddo
enddo
call putdb('SATRAD',0,iret,info,0,zinfo,0)

IF (LHOOK) CALL DR_HOOK('COPIE_RADSTA',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE copie_radsta
