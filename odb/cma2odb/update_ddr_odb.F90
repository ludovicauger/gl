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
REAL(KIND=JPRB) :: zddr(NLENCD1+NLENCD2), zinfo(0)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('UPDATE_DDR_ODB',0,ZHOOK_HANDLE)
call helber('Begin UPDATE_DDR_ODB')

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
!**   Get reasonable defaults from pool#1 at cdname_in database

if (LDddr_init) goto 100

CALL setactivedb(cdname_in)
ipoolno = 1
iret = 0
CALL GETDB('OBSORT_DDRS', 0, iret, info, 0, ZINFO, 0, &
 & MDIDB, MDIDB, ipoolno, MDIDB, MDIDB, MDIDB) 

if (iret /= lenddr) then
  CALL abortdb('UPDATE_DDR_ODB','Unable to fetch the OBSORT_DDRS',iret)
endif

zddr(1:lenddr) = ROBDDR(1:lenddr,MDB_BULKDATA_AT_DDRS)
NRESUPD  = zddr(NCD1NPU)
NO1DVSLV = zddr(NCD11DS); NO1DVLV  = zddr(NCD11DL); NO1DVVA  = zddr(NCD11DV)
NO1DVSLVA = zddr(NCD11DSA); NO1DVLVA = zddr(NCD11DLA); NO1DVVAA = zddr(NCD11DVS)

iret = 0
CALL PUTDB('OBSORT_DDRS', 0, iret, info, 0, ZINFO, 0)

100  continue

!-----------------------------------------------------------------------
!** For each LOCALLY owned pool :
!   (1) Get obstype, codetype and no. of body entries
!   (2) Update ZDDR and pass it to ROBDDR
!   (3) Create DDRS for the current pool

CALL setactivedb(cdname_out)

CALL mypoolsdb(mypools, 0, glob_numpools)

if (kpoolno <= 0) then
  CALL mypoolsdb(mypools, 0, numpools)
  allocate(mypools(numpools))
  CALL mypoolsdb(mypools, size(mypools), numpools)
else
  numpools = 1
  allocate(mypools(numpools))
  mypools(1) = kpoolno
endif

do jpool=1,numpools
  ipoolno = mypools(jpool)

  call helber('Before CALL initddrs')
  CALL initddrs(log_io, ipoolno, KANDAT, KANTIM, knmxupd, glob_numpools, &
   & tsl, numtsl, zddr, lenddr, LDddr_init) 

!-- Pass timeslot info to the @index-table, if asked
  if (LDmake_tslotindex) then
    call helber('Before CALL tslotindex')
    CALL tslotindex(ipoolno,KANDAT,KANTIM,numtsl,tsl)
  endif

!-- Handle the remaining tables (INDEX & DDRS & DESC)
!   ... and possible (lat,lon) & statid transformations (if LDtransform=.true.)

  call helber('Before CALL shuffle_rest')
  CALL shuffle_rest(ipoolno, kandat, kantim, &
   & lenddr, zddr, LDtransform, numtsl, knmxupd) 
enddo ! jpool=1,numpools

deallocate(mypools)

call helber('End UPDATE_DDR_ODB')
IF (LHOOK) CALL DR_HOOK('UPDATE_DDR_ODB',1,ZHOOK_HANDLE)

END SUBROUTINE update_ddr_odb
