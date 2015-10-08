SUBROUTINE RAINGG_GET_TL(YDGEM,PRAINGG_OBS_BUF,KRAINGG_BUF)

!**** *RAINGG_GET_TL* - 4D-VAR RAIN GAUGE ASSIMILATION 

!     P. Lopez   ECMWF   August 2012

!     PURPOSE.
!     -------
!     GET MDB_REPORT_RRFLAG FROM ODB TO GRID-POINT SPACE AND 
!     COMPUTE MEAN PRECIPITATION OVER ALL OBS ASSIGNED TO A GRID POINT.

!**   INTERFACE.
!**   ---------
!**   *CALL* * RAINGG_GET_TL()*  (FROM GP_MODEL_TL)

!     Explicit arguments :


!     Modifications :
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument

!     ------------------------------------------------------------------

USE YOMGEM    , ONLY : TGEM
USE PARKIND1  , ONLY : JPIM     ,JPRB
USE YOMHOOK   , ONLY : LHOOK,   DR_HOOK
USE YOMDB
USE YOMECTAB  , ONLY : NTSLVSTST
USE YOMANCS   , ONLY : RMDI
USE YOMLUN    , ONLY : NULOUT
USE YOMCT3    , ONLY : NSTEP
USE YOMDIMO   , ONLY : NACTIM
USE YOMRAINGG , ONLY : RAINGG_NO_OBS, RAINGG_PASSIVE,&
                     & RAINGG_CONTAMINATED, RAINGG_OK,&
                     & NACCLX, KACCL, KREPTYP
USE YOMVAR    ,ONLY : NSIM4D

IMPLICIT NONE

TYPE(TGEM) , INTENT(INOUT) :: YDGEM
REAL   (KIND=JPRB) ,INTENT(INOUT) :: PRAINGG_OBS_BUF (YDGEM%NGPTOT,NACCLX)
INTEGER(KIND=JPIM) ,INTENT(INOUT) :: KRAINGG_BUF     (YDGEM%NGPTOT,NACCLX)

INTEGER(KIND=JPIM) :: IRAINGG_CNT (YDGEM%NGPTOT)
REAL   (KIND=JPRB), ALLOCATABLE :: ZRAINGG_OBS(:,:)
INTEGER(KIND=JPIM), ALLOCATABLE :: IRAINGG_SEQ(:,:)
INTEGER(KIND=JPIM) :: ILEN, ITS, IITS, JOBS, JROF, ICNT
INTEGER(KIND=JPIM) :: IMAXCNT, IMAXSEQ(1)
INTEGER(KIND=JPIM) :: JBODY, INFO(2), IRET, IBODY
INTEGER(KIND=JPIM) :: ICMBDY, IACCL
INTEGER(KIND=JPIM) :: INSTA, IDSTA(4)
REAL(KIND=JPRB) :: ZHOOK_HANDLE, ZINFO(0)

#include "getdb.h"
#include "putdb.h"

#include "ngedsta.intfb.h"
#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('RAINGG_GET_TL',0,ZHOOK_HANDLE)
ASSOCIATE(NGPTOT=>YDGEM%NGPTOT)

PRAINGG_OBS_BUF(:,:) = 0.0_JPRB
KRAINGG_BUF(:,:) = IBSET(0, RAINGG_NO_OBS)

! Determine obs time slot associated with current time step.
ITS=-1
DO IITS=1,NACTIM
  IF (NTSLVSTST(IITS) == (NSTEP+1)) THEN
    ITS=IITS
    EXIT
  ENDIF
ENDDO

IF (ITS /= -1) THEN

  ! Loop over possible accumulation lengths.
  DO IACCL=1,NACCLX

    INFO(1)=ITS
    INFO(2)=KREPTYP(IACCL)
    
    
    CALL GETDB('RAINGG_GET_RR',0, ILEN, INFO, 2, ZINFO, 0, &
             & -1, ITS, -1, -1, -1, -1)
    
    IF (NSIM4D == 0) THEN
      WRITE(NULOUT,*) 'RAINGG_GET_TL: TIME STEP ',NSTEP,' LINKED TO TIME SLOT ',ITS, &
          & ' FOR REPORT TYPE ',KREPTYP(IACCL),' (',KACCL(IACCL),'h accum.), ILEN=',ILEN
    ENDIF

    IRAINGG_CNT(:) = 0
  
    ! Count all observations assigned to each grid point
    DO JOBS=1,ILEN
      ! Grid point index
      JROF = ROBHDR(JOBS,MDB_GP_NUMBER)
  
      IF ( BTEST(KRAINGG_BUF(JROF,IACCL), RAINGG_NO_OBS) ) THEN
        ! This is the first observation associated with this grid point
        IRAINGG_CNT(JROF) = 1
        KRAINGG_BUF(JROF,IACCL) = ROBHDR(JOBS,MDB_REPORT_RRFLAG)
      ELSE
        ! There is more than one obs for this grid point
        IRAINGG_CNT(JROF) = IRAINGG_CNT(JROF) + 1
  
        ! Rejected observations will be "contaminating" unrejected ones, so
        ! flag this if it happens.
        IF (   (.NOT. RAINGG_OK( KRAINGG_BUF(JROF,IACCL))) &
         & .OR.(.NOT. RAINGG_OK( INT(ROBHDR(JOBS,MDB_REPORT_RRFLAG)))) )  THEN   
          KRAINGG_BUF(JROF,IACCL) = IBSET( KRAINGG_BUF(JROF,IACCL), RAINGG_CONTAMINATED )
        ENDIF
        ! Set status flag for this grid point (merging all obs flags)
        KRAINGG_BUF(JROF,IACCL) = IOR(KRAINGG_BUF(JROF,IACCL),INT(ROBHDR(JOBS,MDB_REPORT_RRFLAG)))
      ENDIF
  
      ICMBDY=MLNKH2B(JOBS+1)-MLNKH2B(JOBS)
      DO JBODY=1,ICMBDY
        IBODY=MLNKH2B(JOBS)+(JBODY-1)
        ! Check for passive monitoring data and flag (we will do this multiple
        ! times but that will not matter)
        CALL NGEDSTA(INT(ROBODY(IBODY,MDBDSTA)),INSTA,IDSTA)     
        IF (IDSTA(2) == 1) KRAINGG_BUF(JROF,IACCL) = IBSET(KRAINGG_BUF(JROF,IACCL), RAINGG_PASSIVE)  
      ENDDO
    ENDDO
  
    ! Allocate arrays for computing bit-reproducible sums
    IMAXCNT = MAXVAL(IRAINGG_CNT)
    IRAINGG_CNT(:) = 0
    ALLOCATE( IRAINGG_SEQ(NGPTOT,IMAXCNT) ) 
    ALLOCATE( ZRAINGG_OBS(NGPTOT,IMAXCNT) ) 
    
    ! Second pass through data - store info
    DO JOBS=1,ILEN
      ! Grid point index
      JROF = ROBHDR(JOBS,MDB_GP_NUMBER)
    
      ICMBDY=MLNKH2B(JOBS+1)-MLNKH2B(JOBS)
      DO JBODY=1,ICMBDY
        IBODY=MLNKH2B(JOBS)+(JBODY-1)
    
        IRAINGG_CNT(JROF) = IRAINGG_CNT(JROF) + 1
        ZRAINGG_OBS(JROF,IRAINGG_CNT(JROF)) = ROBODY(IBODY,MDBVAR)
        IRAINGG_SEQ(JROF,IRAINGG_CNT(JROF)) = INT(ROBODY(IBODY,MDBONM)) 
      ENDDO  
    ENDDO
  
    ! Compute bit-reproducible averages, ordering by ODB sequence number. 
    ! Works for sequence numbers in range 0 - HUGE(IRAINGG_SEQ).
    DO JROF=1,NGPTOT
  
      DO ICNT=1,IRAINGG_CNT(JROF)
        IMAXSEQ = MAXLOC(IRAINGG_SEQ(JROF,1:IRAINGG_CNT(JROF)))
        IRAINGG_SEQ(JROF,IMAXSEQ(1)) = -1
        PRAINGG_OBS_BUF(JROF,IACCL) = PRAINGG_OBS_BUF(JROF,IACCL) + ZRAINGG_OBS(JROF,IMAXSEQ(1))
      ENDDO
  
      IF (IRAINGG_CNT(JROF) > 0) THEN
        ! Finalize average of all valid observations assigned to this grid point
        PRAINGG_OBS_BUF(JROF,IACCL) = PRAINGG_OBS_BUF(JROF,IACCL) / REAL(IRAINGG_CNT(JROF),JPRB)
      ELSE
        ! Set averaged precipitation to missing value if no obs around grid point
        PRAINGG_OBS_BUF(JROF,IACCL) = RMDI
      ENDIF
    ENDDO
  
    DEALLOCATE( IRAINGG_SEQ, ZRAINGG_OBS ) 
  
    CALL PUTDB('RAINGG_GET_RR', 0, IRET, INFO, 0, ZINFO, 0)

  ! Loop over possible accumulation lengths
  ENDDO

ELSE
  IF (NSIM4D == 0) WRITE(NULOUT,*) 'RAINGG_GET_TL: NO MATCHING TIME SLOT FOUND FOR TIME STEP ',NSTEP
ENDIF

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('RAINGG_GET_TL',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE RAINGG_GET_TL
