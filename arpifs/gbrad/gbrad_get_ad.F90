SUBROUTINE GBRAD_GET_AD(YDGEM,PGBRAD_OBS_BUF,PGBRAD_RR_BUF_AD,KGBRAD_BUF)

!**** *GBRAD_GET_AD* - 4D-VAR RADAR RAIN ASSIMILATION

!     P. Lopez   ECMWF    Dec 2008

!     PURPOSE.
!     -------
!     GET MDB_RRVALUEAD FROM ODB TO GRID-POINT SPACE

!**   INTERFACE.
!**   ---------
!**   *CALL* * GBRAD_GET_AD()*  (FROM GP_MODEL_AD)

!     Explicit arguments :


!     Modifications :
!     ---------------
!      K. Yessad (July 2014): Move some variables.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE YOMGEM   , ONLY : TGEM
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDB
USE YOMECTAB  ,ONLY : NTSLVSTST
USE YOMANCS  , ONLY : RMDI
USE YOMCOCTP , ONLY : NGBRAD, NRADRR
USE YOEPHY   , ONLY : YREPHY
USE YOMDIMO  , ONLY : NACTIM
USE YOMLUN   , ONLY : NULOUT
USE YOMCT3   , ONLY : NSTEP
USE YOMRIP   , ONLY : YRRIP
USE YOMGBRAD , ONLY : GBRAD_NO_OBS, GBRAD_CONTAMINATED, GBRAD_OK

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TGEM) , INTENT(INOUT) :: YDGEM
REAL(KIND=JPRB)    ,INTENT(INOUT) :: PGBRAD_OBS_BUF(YDGEM%NGPTOT)
REAL(KIND=JPRB)    ,INTENT(INOUT) :: PGBRAD_RR_BUF_AD(YDGEM%NGPTOT)
INTEGER(KIND=JPIM) ,INTENT(INOUT) :: KGBRAD_BUF(YDGEM%NGPTOT)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IGBRAD_CNT (YDGEM%NGPTOT)
REAL   (KIND=JPRB), ALLOCATABLE :: ZGBRAD_OBS(:,:), ZGBRAD_RR_AD(:,:)
INTEGER(KIND=JPIM), ALLOCATABLE :: IGBRAD_SEQ(:,:)
INTEGER(KIND=JPIM) :: ILEN, ITS, IITS, JOBS, IACCPER, JLSTEP, JROF, ICNT
INTEGER(KIND=JPIM) :: IMAXCNT, IMAXSEQ(1)
INTEGER(KIND=JPIM) :: IOBSTYPE, ICDTYP
INTEGER(KIND=JPIM) :: JBODY, INFO(2), IRET, IBODY
INTEGER(KIND=JPIM) :: ICMBDY
REAL(KIND=JPRB) :: ZHOOK_HANDLE, ZINFO(0)

!     ------------------------------------------------------------------

#include "getdb.h"
#include "putdb.h"

#include "openmp_obs.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GBRAD_GET_AD',0,ZHOOK_HANDLE)
ASSOCIATE(NPRACCL=>YREPHY%NPRACCL, &
 & NGPTOT=>YDGEM%NGPTOT, &
 & TSTEP=>YRRIP%TSTEP)
!     ------------------------------------------------------------------

PGBRAD_OBS_BUF(:)=0.0_JPRB
PGBRAD_RR_BUF_AD(:)=0.0_JPRB
KGBRAD_BUF(:)=IBSET(0, GBRAD_NO_OBS)

IOBSTYPE=NGBRAD
ICDTYP=NRADRR

! Accumulation period number
IACCPER=INT(TSTEP*NSTEP/NPRACCL)+1
! Model time step corresponding to end of accumulation period
JLSTEP=NINT(NPRACCL/TSTEP)*IACCPER-1
! Determine obs time slot 
ITS=-1
DO IITS=1,NACTIM
  IF (NTSLVSTST(IITS) > JLSTEP) THEN
    ITS=IITS
    EXIT
  ENDIF
ENDDO

IF (ITS /= -1) THEN

  INFO(1)=ITS
  INFO(2)=ITS
  
  WRITE(NULOUT,*) 'GBRAD_GET_AD: TIME STEP ',NSTEP,' LINKED TO TIME SLOT ',INFO(1)
  
  CALL GETDB('GBRAD_GET_RR',0, ILEN, INFO, 2, ZINFO, 0, &
   & -1, ITS, -1, IOBSTYPE, ICDTYP, -1)

  IGBRAD_CNT(:) = 0
  
  ! Count all observations assigned to each grid point
  DO JOBS=1,ILEN
    ! Grid point index
    JROF = ROBHDR(JOBS,MDB_GP_NUMBER)

    IF ( BTEST(KGBRAD_BUF(JROF), GBRAD_NO_OBS) ) THEN
      ! This is the first observation associated with this grid point
      IGBRAD_CNT(JROF) = 1
      KGBRAD_BUF(JROF) = ROBHDR(JOBS,MDB_REPORT_RRFLAG)
    ELSE
      ! There is more than one obs for this grid point
      IGBRAD_CNT(JROF) = IGBRAD_CNT(JROF) + 1

      ! Rejected observations will be "contaminating" unrejected ones, so
      ! flag this if it happens.
      IF (   (.NOT. GBRAD_OK( KGBRAD_BUF(JROF))) &
       & .OR.(.NOT. GBRAD_OK( INT(ROBHDR(JOBS,MDB_REPORT_RRFLAG)))) )  THEN   
        KGBRAD_BUF(JROF) = IBSET( KGBRAD_BUF(JROF), GBRAD_CONTAMINATED )
      ENDIF
      ! Set status flag for this grid point (merging all obs flags)
      KGBRAD_BUF(JROF) = IOR(KGBRAD_BUF(JROF),INT(ROBHDR(JOBS,MDB_REPORT_RRFLAG)))
    ENDIF
  ENDDO

  ! Allocate arrays for computing bit-reproducible sums
  IMAXCNT = MAXVAL(IGBRAD_CNT)
  IGBRAD_CNT(:) = 0
  ALLOCATE( IGBRAD_SEQ (NGPTOT,IMAXCNT) ) 
  ALLOCATE( ZGBRAD_OBS (NGPTOT,IMAXCNT) ) 
  ALLOCATE( ZGBRAD_RR_AD (NGPTOT,IMAXCNT) ) 
  
  ! Second pass through data - store info
  DO JOBS=1,ILEN
    ! Grid point index
    JROF = ROBHDR(JOBS,MDB_GP_NUMBER)
  
    ICMBDY=MLNKH2B(JOBS+1)-MLNKH2B(JOBS)
    DO JBODY=1,ICMBDY
      IBODY=MLNKH2B(JOBS)+(JBODY-1)
  
      IGBRAD_CNT(JROF) = IGBRAD_CNT(JROF) + 1
      ZGBRAD_OBS(JROF,IGBRAD_CNT(JROF)) = ROBODY(IBODY,MDBVAR)
      ZGBRAD_RR_AD(JROF,IGBRAD_CNT(JROF)) = ROBODY(IBODY,MDB_RRVALUEAD)
      IGBRAD_SEQ(JROF,IGBRAD_CNT(JROF)) = INT(ROBODY(IBODY,MDBONM)) 
    ENDDO  
  ENDDO

  ! Compute bit-reproducible sums, ordering by ODB sequence number. 
  ! Works for sequence numbers in range 0 - HUGE(IGBRAD_SEQ).
  DO JROF=1,NGPTOT

    DO ICNT=1,IGBRAD_CNT(JROF)
      IMAXSEQ = MAXLOC(IGBRAD_SEQ(JROF,1:IGBRAD_CNT(JROF)))
      IGBRAD_SEQ(JROF,IMAXSEQ(1)) = -1
      ! Sum up precipitation over all obs 
      PGBRAD_OBS_BUF (JROF) = PGBRAD_OBS_BUF (JROF) + ZGBRAD_OBS (JROF,IMAXSEQ(1))
      ! Sum up adjoint input over all obs
      PGBRAD_RR_BUF_AD (JROF) = PGBRAD_RR_BUF_AD (JROF) + ZGBRAD_RR_AD(JROF,IMAXSEQ(1))
    ENDDO

    IF (IGBRAD_CNT(JROF) > 0) THEN
      ! Finalize average of all valid observations assigned to this grid point
      PGBRAD_OBS_BUF(JROF) = PGBRAD_OBS_BUF(JROF) / REAL(IGBRAD_CNT(JROF),JPRB)
    ELSE
      ! Set averaged precipitation to missing value if no obs around grid point
      PGBRAD_OBS_BUF(JROF) = RMDI
    ENDIF
  ENDDO

  DEALLOCATE( IGBRAD_SEQ, ZGBRAD_OBS, ZGBRAD_RR_AD ) 
  
  CALL PUTDB('GBRAD_GET_RR', 0, IRET, INFO, 0, ZINFO, 0)

ELSE
  WRITE(NULOUT,*) 'GBRAD_GET_AD: NO MATCHING TIME SLOT FOUND FOR TIME STEP ',NSTEP
ENDIF

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GBRAD_GET_AD',1,ZHOOK_HANDLE)
#include "openmp_obs_undef.h"

END SUBROUTINE GBRAD_GET_AD
