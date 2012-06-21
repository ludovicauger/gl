SUBROUTINE t2m_analysis

#include "tsmbkind.h"
#include "hugekind.h"

USE YOMSSA   , ONLY : NMAXSCAN ,L_T2M_ANALYSIS,&
            &L_RH2M_ANALYSIS,L_OI, SCAN_RAD_2M
USE YOMIODSSA, ONLY : NULOUT
USE YOMSUR   , ONLY : RMXHSG
USE COMOBS   , ONLY : N_T2M    ,N_RH2M
USE YOMARRAYS, ONLY : INDEXV   ,T2M      ,RH2M     ,RINCR    ,&
            &TOTALINCR,SAVEINC
USE NMBRING  , ONLY : NVNUMB
USE PAROBS
use yomiod, only : nout, nstderr


IMPLICIT NONE


! === END OF INTERFACE BLOCK ===
INTERFACE
#include "sucsnw.h"
#include "scan_obs.h"
#include "statsr.h"
#include "polar_mirror.h"
#include "lon_wraps.h"
#include "alloc_mem.h"
#include "oiupd.h"
END INTERFACE


REAL_B, parameter :: zeps = 0.001_JPRB

character clscan*1, clname*4
INTEGER_M :: ivarno, jscan, j
REAL_B :: zmxhdf
INTEGER_M :: ilandsea
logical LL_update_orog, LL_ignore_mask
logical, parameter :: LL_reject = .TRUE.
INTEGER_M :: i_rejected

REAL_B, pointer :: zfield(:)
INTEGER_M, pointer :: ipval

!-----------------------------------------------------------------------
!**   Timer
INTEGER_M :: t1, t2, iusrcl
external iusrcl
REAL_H :: timediff
timediff(t1,t2) = dble(t2-t1)/1000.0_JPRB

if (L_t2m_analysis) then
  write(NOUT,*)'T2M_ANALYSIS: 2 meter temperature analysis'
else if (L_rh2m_analysis) then
  write(NOUT,*)'T2M_ANALYSIS: 2 meter relative humidity analysis'
else
  write(nstderr,*)'T2M_ANALYSIS: Invalid analysis type'
  call ENDRUN
endif


1001 format(10x,a,f20.2,' meters')
1002 format(i8,a,f20.2,' meters')
do jscan=1,nmaxscan
  write(NOUT,1002) jscan,')        SCAN RADIUS : ',SCAN_RAD_2M(jscan)
enddo
write(NOUT,1001) 'MAX VERT. DISTANCE : ',RMXHSG

zmxhdf = 0     ! No height correlation i.e. call to CORWVZ is ignored in SUCSNW
ilandsea = -1
LL_update_orog = .TRUE.
LL_ignore_mask = .FALSE.

!--   Note: Array pointed by the zfield() will be overwritten

if (L_t2m_analysis) then
  ivarno = NVNUMB(10)
  zfield => T2M
  ipval => n_t2m
  clname = ' T2M'
else if (L_rh2m_analysis) then
  ivarno = NVNUMB(7)
  zfield => RH2M
  ipval => n_rh2m
  clname = 'RH2M'
endif

write(NOUT,*)'T2M_ANALYSIS: Obs. subset size: ',ipval
i_rejected = ipval

call ALLOC_MEM('SAVEINC') ! Amount of space allocated depends on nmaxscan value
TOTALINCR(:) = zfield(:)

do jscan=1,nmaxscan

!**   Start timer
  t1 = iusrcl()

  write(clscan,'(i1)') jscan

!--   Statistics about first guess field at scan no. <jscan>

  CALL STATSR(clname//' FIRST GUESS of SCAN#'//clscan, zfield)

!--   Calculate first guess departure at observation points
!     - done via SCAN_OBS that in turn calls FG2OBS
!     - rejects observations that may not fulfill on criteria
!     - model orography is calculated at obs. points only during the first scan

  CALL SCAN_OBS('INTERPOLATION',&
   &zfield, &
   &ilandsea, jpraw_departure,&
   &LL_update_orog, LL_reject)

  LL_update_orog = .FALSE. ! Perform model orog. update only once

!--   Initialize
  RINCR(:) = 0
  INDEXV(:) = 0

!--   Calculate real increment due to the obs. departures just calculated
!     Arrays RINCR & INDEXV get updated

  if (L_OI) then
    write(NOUT,*)'*** Using optimal interpolation ***'
    CALL OIUPD(SCAN_RAD_2M(jscan),ivarno,zmxhdf,ipval,&
     &jpraw_departure, LL_ignore_mask)
  else
    CALL SUCSNW(SCAN_RAD_2M(jscan),ivarno,zmxhdf,ipval,&
     &jpraw_departure, LL_ignore_mask)
  endif

!--   Construct the analysis after this scan field
!     If the scan was the last one, then this the final
!     analysis field, too

  WHERE (INDEXV(:) == ivarno)
    zfield(:) = zfield(:) + RINCR(:)
  END WHERE

  call POLAR_MIRROR(zfield)
  call LON_WRAPS(zfield, 1)

  CALL STATSR(clname//' INCREMENT of SCAN#'//clscan, RINCR, zeps)

!--   Save increment RINCR for diagnostic plotting & summary print purposes
  if (.not. L_OI) then
    SAVEINC(:,jscan) = RINCR(:)
  endif

!--   If last scan, save total increment
!     Note, that the R/H-side of TOTALINCR(:) contains 
!     (input) backround field; i.e. zfield(:) before scans
  if (jscan == nmaxscan) then
    TOTALINCR(:) = zfield(:) - TOTALINCR(:)
  endif

!**   End timer
  t2 = iusrcl()

  write(NULOUT,9002) 'T2M_ANALYSIS',jscan, timediff(t1,t2)
  write(NOUT  ,9002) 'T2M_ANALYSIS',jscan, timediff(t1,t2)
  9002 format(/,' === ',a,' : Scan#',i1,' : Time = ',f10.4,' sec.')

  write(NOUT,'(///)')

enddo

CALL STATSR(clname//' ANALYZED FIELD', zfield)

i_rejected = i_rejected - ipval
write(NOUT,*)'T2M_ANALYSIS: No. of obs. rejected: ',i_rejected

END SUBROUTINE t2m_analysis
