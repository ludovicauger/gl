SUBROUTINE update_ddr_odb(log_io, cdname_in, cdname_out, &
 & kandat, kantim, kpoolno, knmxupd, &
 & LDtransform, LDddr_init, LDmake_tslotindex) 

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE PARCMA   , ONLY : JPMXOTP
USE YOMCT0B, ONLY : LECMWF
USE YOMCMDDR 
USE YOMSTDIN , ONLY : NUM_TIME_SLOTS,TIME_INIT_YYYYMMDD,TIME_INIT_HHMMSS
USE YOMPER   , ONLY : TIME_SLOT_YYYYMMDD,TIME_SLOT_HHMMSS
USE YOMDB
USE YOMCMA
USE odb_module

! P.Marguinaud : 07-Nov-2012 Fix unallocated array argument

IMPLICIT NONE
INTERFACE
#include "setactivedb.h"
#include "getdb.h"
#include "abortdb.h"
#include "putdb.h"
#include "shuffle_rest.h"
END INTERFACE

INTEGER(KIND=JPIM)       , intent(in) :: log_io, kandat, kantim, kpoolno, knmxupd
character(len=*), intent(in) :: cdname_in, cdname_out
logical         , intent(in) :: LDtransform, LDddr_init, LDmake_tslotindex

! === END OF INTERFACE BLOCK ===

INTEGER(KIND=JPIM) :: numtsl, t, j
INTEGER(KIND=JPIM) :: tsl(0:NUM_TIME_SLOTS,2)
INTEGER(KIND=JPIM) :: info(0)
INTEGER(KIND=JPIM) :: lenddr, iret, jpool, ipoolno, numpools, glob_numpools
INTEGER(KIND=JPIM), allocatable :: mypools(:)
INTEGER(KIND=JPIM) :: mypools0(0)
character(len=128) :: retrieval_name
REAL(KIND=JPRB) :: zddr(NLENCD1+NLENCD2), zinfo(0)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('UPDATE_DDR_ODB',0,ZHOOK_HANDLE)

lenddr = size(zddr)

if (NUM_TIME_SLOTS > 0) then
  tsl(:,:) = 0
  tsl(0,1) = TIME_INIT_YYYYMMDD
  tsl(0,2) = TIME_INIT_HHMMSS
  do t=1,NUM_TIME_SLOTS
    j = (t-1)*NTSL_STEPSIZE
    tsl(t,1) = TIME_SLOT_YYYYMMDD(t)
    tsl(t,2) = TIME_SLOT_HHMMSS(t)
  enddo
  numtsl = NUM_TIME_SLOTS
else
  numtsl = 0
endif

!-----------------------------------------------------------------------
!** For each LOCALLY owned pool :
!   (1) Get obstype, codetype and no. of body entries
!   (2) Update ZDDR and pass it to ROBDDR

CALL setactivedb(cdname_out)

CALL mypoolsdb(mypools0, 0, glob_numpools)

if (kpoolno <= 0) then
  CALL mypoolsdb(mypools0, 0, numpools)
  allocate(mypools(numpools))
  CALL mypoolsdb(mypools, size(mypools), numpools)
else
  numpools = 1
  allocate(mypools(numpools))
  mypools(1) = kpoolno
endif

do jpool=1,numpools
  ipoolno = mypools(jpool)

!-- Pass timeslot info to the @index-table, if asked
  if (LDmake_tslotindex) then
    CALL tslotindex(ipoolno,KANDAT,KANTIM,numtsl,tsl)
  endif

!-- Handle the remaining tables (INDEX & DESC)
!   ... and possible (lat,lon) & statid transformations (if LDtransform=.true.)

  CALL shuffle_rest(ipoolno, kandat, kantim, &
   & lenddr, zddr, LDtransform, numtsl, tsl, knmxupd) 
enddo ! jpool=1,numpools

deallocate(mypools)

IF (LHOOK) CALL DR_HOOK('UPDATE_DDR_ODB',1,ZHOOK_HANDLE)

END SUBROUTINE update_ddr_odb
