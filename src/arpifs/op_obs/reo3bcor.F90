SUBROUTINE REO3BCOR(ROBODY, & 
                  & KOBS,KSAT,KSENS,P_ZSOE)

!**** *REO3BCOR - Calculates bias correction for ozone data

!     PURPOSE
!     -------
!     Routine called by hrert.F90 to estimate bias for reo3 ozone layers
!     and load bias into odb for later use by analysis.

!     INPUT
!     -----
!     kobs      - report pointer
!     ksat      - satellite id                            
!     ksens     - observation sensor id                            
!     zsoe      - solar elevation (used as predictor)

!     OUTPUT
!     ------
!     NONE

!     EXTERNALS
!     ---------
!     NONE

!     AUTHOR
!     ------
!     Antje Dethof 28/04/2003

!     MODIFICATIONS
!     -------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!---------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM, JPRB, JPRD
<<<<<<< HEAD
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
=======
USE YOMHOOK   ,ONLY : LHOOK, DR_HOOK
>>>>>>> mf-CY46T1_bf.02

USE YOM_REO3_BCOR, ONLY : O3BC_INFO,NBC_INFO
USE YOMLUN   , ONLY : NULOUT   
USE YOMANCS  , ONLY : RMDI
USE VARNO_MODULE, ONLY : VARNO
USE IFS_DBASE_VIEW_MOD, ONLY: IFS_DBASE_VIEW
USE YOMVAR   , ONLY : LMONITOR_OBSTATFC
IMPLICIT NONE

TYPE(IFS_DBASE_VIEW), INTENT(INOUT)  :: ROBODY 
INTEGER(KIND=JPIM),INTENT(IN)    :: KOBS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSAT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSENS 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_ZSOE 
! Local variables
INTEGER(KIND=JPIM) :: JC,JCOR,JPRED,JBODY
REAL(KIND=JPRB)    :: ZBIAS
REAL(KIND=JPRB), ALLOCATABLE    :: ZPREDS(:)    ! Predictors needed
LOGICAL, ALLOCATABLE :: LLGOOD_PREDS(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "fcobs.func.h"


!====================================================

!*    1    Preparations
!         ------------

IF (LHOOK) CALL DR_HOOK('REO3BCOR',0,ZHOOK_HANDLE)
IF(NBC_INFO <= 0 .AND. LHOOK) CALL DR_HOOK('REO3BCOR',1,ZHOOK_HANDLE)
IF(NBC_INFO <= 0) RETURN

JCOR=0
DO JC=1,NBC_INFO
  IF(O3BC_INFO(JC)%SAT_ID == KSAT   &
   & .AND. O3BC_INFO(JC)%SENSOR == KSENS) JCOR = JC  
ENDDO

!IF (jcor <= 0) THEN
!  WRITE(nulout,*) 'INFO REO3BCOR: No bias correction information available!'
!  WRITE(nulout,*) '  Satid,sensor:',ksat,ksens
!  WRITE(nulout,*) '  No bias correction calculated.'
! RETURN
!ENDIF

!     2   Compute bias from model input
!         -----------------------------

IF(O3BC_INFO(JCOR)%NPREDS > 0)THEN

  ALLOCATE(ZPREDS(O3BC_INFO(JCOR)%NPREDS))
  ALLOCATE(LLGOOD_PREDS(O3BC_INFO(JCOR)%NPREDS))
  LLGOOD_PREDS=.FALSE.

  DO JPRED = 1, O3BC_INFO(JCOR)%NPREDS
    SELECT CASE (TRIM(O3BC_INFO(JCOR)%PRED_NAME(JPRED)))
    CASE ('soe')
      IF( P_ZSOE /= RMDI )THEN
        ZPREDS(JPRED) = P_ZSOE
      ELSE
        WRITE(NULOUT,*) 'WARNING REO3BCOR: soe not avail.'
        WRITE(NULOUT,*) '  satid,sensor',O3BC_INFO(JCOR)%SAT_ID,&
         & O3BC_INFO(JCOR)%SENSOR  
        WRITE(NULOUT,*) '  No bias correction calculated.'
        DEALLOCATE(ZPREDS)
        IF (LHOOK) CALL DR_HOOK('REO3BCOR',1,ZHOOK_HANDLE)
        RETURN
      ENDIF
    CASE DEFAULT
      WRITE(NULOUT,*) 'WARNING REO3BCOR: Unimplemented predictor name: '//&
       & TRIM(O3BC_INFO(JCOR)%PRED_NAME(JPRED))  
      WRITE(NULOUT,*) '  No bias correction calculated.'
      DEALLOCATE(ZPREDS)
      IF (LHOOK) CALL DR_HOOK('REO3BCOR',1,ZHOOK_HANDLE)
      RETURN
    END SELECT
  ENDDO

!     3   Apply correction
!         ----------------

  ZBIAS=0.0_JPRB
  WHERE(ZPREDS >= O3BC_INFO(JCOR)%PRED_MIN .AND. &
     & ZPREDS <= O3BC_INFO(JCOR)%PRED_MAX)  
    LLGOOD_PREDS = .TRUE.
  ELSEWHERE
    LLGOOD_PREDS = .FALSE.
  ENDWHERE

  IF (ANY(LLGOOD_PREDS)) THEN
    ZBIAS = O3BC_INFO(JCOR)%COEF(0)     &
     & + SUM(ZPREDS*O3BC_INFO(JCOR)%COEF(1:O3BC_INFO(JCOR)%NPREDS), &
     & MASK = LLGOOD_PREDS)  
  ELSE
    WRITE(NULOUT,*) 'INFO REO3BCOR: Outside valid range of predictors.'
    WRITE(NULOUT,*) '  No bias correction calculated.'
  ENDIF

!     4   Load biases into ODB
!         --------------------
  IF (.NOT. LMONITOR_OBSTATFC) THEN
  DO JBODY= ROBODY%REPORT_START_ROW(KOBS),ROBODY%REPORT_END_ROW(KOBS)      ! loop body entries 
    IF(ROBODY%BODY%VARNO(JBODY) == VARNO%O3LAY) THEN  ! Found reo3 datum
      IF(ROBODY%BODY%OBSVALUE(JBODY) /= RMDI) THEN 
        ROBODY%BODY%BIASCORR(JBODY)= ROBODY%BODY%OBSVALUE(JBODY)*ZBIAS !Bias estimate
      ELSE
        ROBODY%BODY%BIASCORR(JBODY)=RMDI
      ENDIF
    ENDIF
  ENDDO
  ENDIF
!*    5   Tidy up
!         -------

  DEALLOCATE(ZPREDS)
  DEALLOCATE(LLGOOD_PREDS)
!ELSE
!  WRITE(nulout,*) 'REO3BCOR: No bias correction applied'
!  WRITE(nulout,*) '  satid,sensor',o3bc_info(jcor)%sat_id,&
!    &                o3bc_info(jcor)%sensor
ENDIF

IF (LHOOK) CALL DR_HOOK('REO3BCOR',1,ZHOOK_HANDLE)


END SUBROUTINE REO3BCOR
