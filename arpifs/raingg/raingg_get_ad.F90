SUBROUTINE RAINGG_GET_AD(YDGEM,PRAINGG_OBS_BUF,PRAINGG_RR_BUF_AD,KRAINGG_BUF)

!**** *RAINGG_GET_AD* - 4D-VAR RAIN GAUGE ASSIMILATION

!     P. Lopez   ECMWF   August 2012

!     PURPOSE.
!     -------
!     GET MDB_RRVALUEAD FROM ODB TO GRID-POINT SPACE

!**   INTERFACE.
!**   ---------
!**   *CALL* * RAINGG_GET_AD()*  (FROM GP_MODEL_AD)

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
USE YOMDIMO   , ONLY : NACTIM
USE YOMLUN    , ONLY : NULOUT, NULERR
USE YOMCT3    , ONLY : NSTEP
USE YOMRAINGG , ONLY : RAINGG_NO_OBS, RAINGG_CONTAMINATED, RAINGG_OK,&
                     & NACCLX, KACCL, KACCLT, KREPTYP, NACCTOT,&
                     & NACCST, NACCEND
USE YOMVAR    , ONLY : NSIM4D

IMPLICIT NONE

TYPE(TGEM) , INTENT(INOUT) :: YDGEM
REAL(KIND=JPRB)    ,INTENT(INOUT) :: PRAINGG_OBS_BUF   (YDGEM%NGPTOT,NACCTOT)
REAL(KIND=JPRB)    ,INTENT(INOUT) :: PRAINGG_RR_BUF_AD (YDGEM%NGPTOT,NACCTOT)
INTEGER(KIND=JPIM) ,INTENT(INOUT) :: KRAINGG_BUF       (YDGEM%NGPTOT,NACCTOT)

INTEGER(KIND=JPIM) :: IRAINGG_CNT (YDGEM%NGPTOT)
REAL   (KIND=JPRB), ALLOCATABLE :: ZRAINGG_OBS (:,:), ZRAINGG_RR_AD (:,:)
INTEGER(KIND=JPIM), ALLOCATABLE :: IRAINGG_SEQ (:,:)
INTEGER(KIND=JPIM) :: ILEN, ITS, IITS, JOBS, JLSTEP, JROF, ICNT
INTEGER(KIND=JPIM) :: IMAXCNT, IMAXSEQ(1)
INTEGER(KIND=JPIM) :: JBODY, INFO(2), IRET, IBODY
INTEGER(KIND=JPIM) :: ICMBDY, IACCL, IACC
REAL(KIND=JPRB) :: ZHOOK_HANDLE, ZINFO(0)

#include "getdb.h"
#include "putdb.h"

#include "abor1.intfb.h"
#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('RAINGG_GET_AD',0,ZHOOK_HANDLE)
ASSOCIATE(NGPTOT=>YDGEM%NGPTOT)

PRAINGG_OBS_BUF   (:,:) = 0.0_JPRB
PRAINGG_RR_BUF_AD (:,:) = 0.0_JPRB
KRAINGG_BUF       (:,:) = IBSET(0, RAINGG_NO_OBS)

! Loop over all possible accumulations.
DO IACC = 1, NACCTOT

  ! All rain obs associated to steps between NACCST(IACC) and NACCEND(IACC) should contribute 
  ! to the adjoint (adjoint input = gradient of cost function w.r.t. obs = constant in time).
  IF (NSTEP >= NACCST(IACC) .AND. NSTEP <= NACCEND(IACC)) THEN

    ! Determine obs time slot associated with the model time step that correspond to
    ! the end of the current accumulation period.
    ITS = -1
    JLSTEP = NACCEND(IACC)
    DO IITS = 1, NACTIM
      IF (NTSLVSTST(IITS) == JLSTEP+1) THEN
        ITS = IITS
        EXIT
      ENDIF
    ENDDO
  
    IF (ITS /= -1) THEN
  
      DO IACCL = 1, NACCLX
        IF (KACCLT(IACC) == KACCL(IACCL)) EXIT
        IF (IACCL == NACCLX) THEN
          WRITE(NULERR,'(A,I4)') 'RAINGG_GET_AD: No matching accumulation lentgh index found for KACCLT=',&
                                & KACCLT(IACC),' in list KACCL=',KACCL
          CALL ABOR1('RAINGG_GET_AD: Check list of available accumulation lengths (KACCL) in RAINGG_SETUP')
        ENDIF
      ENDDO
   
      INFO(1)=ITS
      INFO(2)=KREPTYP(IACCL)
            
      CALL GETDB('RAINGG_GET_RR',0, ILEN, INFO, 2, ZINFO, 0, &
               & -1, ITS, -1, -1, -1, -1)
    
      IF (NSIM4D == 0) THEN
        WRITE(NULOUT,*) 'RAINGG_GET_AD: ALL OBS FOR TIME STEP ',JLSTEP,&
           & ' LINKED TO TIME SLOT ',ITS,' AND ',&
           & ' FOR REPORT TYPE ',KREPTYP(IACCL),' (',KACCL(IACCL),'h accum.), ILEN=',ILEN
      ENDIF
      
      IRAINGG_CNT(:) = 0
      
      ! Count all observations assigned to each grid point.
      DO JOBS = 1, ILEN
        ! Grid point index
        JROF = ROBHDR(JOBS,MDB_GP_NUMBER)
    
        IF ( BTEST(KRAINGG_BUF(JROF,IACC), RAINGG_NO_OBS) ) THEN
          ! This is the first observation associated with this grid point.
          IRAINGG_CNT(JROF) = 1
          KRAINGG_BUF(JROF,IACC) = ROBHDR(JOBS,MDB_REPORT_RRFLAG)
        ELSE
          ! There is more than one obs for this grid point
          IRAINGG_CNT(JROF) = IRAINGG_CNT(JROF) + 1
    
          ! Rejected observations will be "contaminating" unrejected ones, so
          ! flag this if it happens.
          IF (   (.NOT. RAINGG_OK( KRAINGG_BUF(JROF,IACC))) &
           & .OR.(.NOT. RAINGG_OK( INT(ROBHDR(JOBS,MDB_REPORT_RRFLAG)))) )  THEN   
            KRAINGG_BUF(JROF,IACC) = IBSET( KRAINGG_BUF(JROF,IACC), RAINGG_CONTAMINATED )
          ENDIF
          ! Set status flag for this grid point (merging all obs flags)
          KRAINGG_BUF(JROF,IACC) = IOR(KRAINGG_BUF(JROF,IACC), INT(ROBHDR(JOBS,MDB_REPORT_RRFLAG)))
        ENDIF
      ENDDO
    
      ! Allocate arrays for computing bit-reproducible sums.
      IMAXCNT = MAXVAL(IRAINGG_CNT)
      IRAINGG_CNT(:) = 0
      ALLOCATE( IRAINGG_SEQ (NGPTOT,IMAXCNT) ) 
      ALLOCATE( ZRAINGG_OBS (NGPTOT,IMAXCNT) ) 
      ALLOCATE( ZRAINGG_RR_AD (NGPTOT,IMAXCNT) ) 
      
      ! Second pass through data - store info
      DO JOBS = 1, ILEN
        ! Grid point index
        JROF = ROBHDR(JOBS,MDB_GP_NUMBER)
      
        ICMBDY=MLNKH2B(JOBS+1)-MLNKH2B(JOBS)
        DO JBODY=1,ICMBDY
          IBODY=MLNKH2B(JOBS)+(JBODY-1)
      
          IRAINGG_CNT(JROF) = IRAINGG_CNT(JROF) + 1
          ZRAINGG_OBS(JROF,IRAINGG_CNT(JROF)) = ROBODY(IBODY,MDBVAR)
          ZRAINGG_RR_AD(JROF,IRAINGG_CNT(JROF)) = ROBODY(IBODY,MDB_RRVALUEAD)
          IRAINGG_SEQ(JROF,IRAINGG_CNT(JROF)) = INT(ROBODY(IBODY,MDBONM)) 
        ENDDO  
      ENDDO
    
      ! Compute bit-reproducible sums, ordering by ODB sequence number. 
      ! Works for sequence numbers in range 0 - HUGE(IRAINGG_SEQ).
      DO JROF=1,NGPTOT
    
        DO ICNT = 1, IRAINGG_CNT(JROF)
          IMAXSEQ = MAXLOC(IRAINGG_SEQ(JROF,1:IRAINGG_CNT(JROF)))
          IRAINGG_SEQ(JROF,IMAXSEQ(1)) = -1
          ! Here, distinction needs to be made between the various overlapping accumulation. 
          ! periods available.
          ! Sum up precipitation amounts over all obs present in grid box.
          PRAINGG_OBS_BUF (JROF,IACC) = PRAINGG_OBS_BUF (JROF,IACC) + ZRAINGG_OBS (JROF,IMAXSEQ(1))
          ! Sum up adjoint inputs over all obs present in grid box.
          PRAINGG_RR_BUF_AD (JROF,IACC) = PRAINGG_RR_BUF_AD (JROF,IACC) + ZRAINGG_RR_AD(JROF,IMAXSEQ(1))
        ENDDO
  
        IF (IRAINGG_CNT(JROF) > 0) THEN
          ! Finalize average of all valid observations assigned to this grid point and 
          ! for each overlapping accumulation periods available. 
          PRAINGG_OBS_BUF(JROF,IACC) = PRAINGG_OBS_BUF(JROF,IACC) / REAL(IRAINGG_CNT(JROF),JPRB)
        ELSE
          ! Set averaged precipitation to missing value if no obs around grid point.
          PRAINGG_OBS_BUF(JROF,IACC) = RMDI
        ENDIF
  
      ENDDO
    
      DEALLOCATE( IRAINGG_SEQ, ZRAINGG_OBS, ZRAINGG_RR_AD ) 
      
      CALL PUTDB('RAINGG_GET_RR', 0, IRET, INFO, 0, ZINFO, 0)
  
    ELSE
      IF (NSIM4D == 0) WRITE(NULOUT,*) 'RAINGG_GET_AD: NO MATCHING TIME SLOTS FOUND FOR TIME STEP ',JLSTEP, &
                    & ' AND FOR ',KACCLT(IACC),'h ACCUMULATION'
    ENDIF

  ! Check on time step range.
  ENDIF

! Loop over possible accumulations.
ENDDO

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('RAINGG_GET_AD',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE RAINGG_GET_AD
