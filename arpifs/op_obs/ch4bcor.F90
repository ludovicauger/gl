SUBROUTINE CH4BCOR(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU, & 
                 & KOBS,KSAT,KSENS,P_ZSOE)

!**** *CH4BCOR - Calculates bias correction for ozone data

!     PURPOSE
!     -------
!     Routine called by hrert.F90 to estimate bias for methane layers
!     and load bias into odb for later use by analysis.

!     INPUT
!     -----
!     kobs      - report pointer
!     ksat      - satellite id                            
!     ksens     - observation sensor id                            
!     zvarno    - variable number

!     OUTPUT
!     ------
!     NONE

!     EXTERNALS
!     ---------
!     NONE

!     AUTHOR
!     ------
!     Richard Engelen 04/03/2008

!     MODIFICATIONS
!     -------------

!---------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOM_REO3_BCOR, ONLY : CH4BC_INFO,NCH4BC_INFO
USE YOMLUN   , ONLY : NULOUT   
USE YOMANCS  , ONLY : RMDI
USE VARNO_MODULE, ONLY : VARNO
USE ODB_INTERFACE, ONLY: AVIEW
USE YOMVNMB  , ONLY : NVNUMB

IMPLICIT NONE

TYPE(AVIEW), INTENT(INOUT)       :: ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU 
INTEGER(KIND=JPIM),INTENT(IN)    :: KOBS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSAT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSENS 
!INTEGER(KIND=JPRB),INTENT(IN)    :: KVARNO 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_ZSOE 
! Local variables
INTEGER(KIND=JPIM) :: JC,JCOR,JPRED,JBODY
REAL(KIND=JPRB)    :: ZBIAS, ZVALUE
REAL(KIND=JPRB), ALLOCATABLE    :: ZPREDS(:)    ! Predictors needed
LOGICAL, ALLOCATABLE :: LLGOOD_PREDS(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "fcobs.func.h"


!====================================================

!*    1    Preparations
!         ------------

IF (LHOOK) CALL DR_HOOK('CH4BCOR',0,ZHOOK_HANDLE)
IF(NCH4BC_INFO <= 0 .AND. LHOOK) CALL DR_HOOK('CH4BCOR',1,ZHOOK_HANDLE)
IF(NCH4BC_INFO <= 0) RETURN

JCOR=0
DO JC=1,NCH4BC_INFO
  IF(CH4BC_INFO(JC)%SAT_ID == KSAT   &
   & .AND. CH4BC_INFO(JC)%SENSOR == KSENS) JCOR = JC  
ENDDO

IF (JCOR <= 0) THEN
!  WRITE(nulout,*) 'INFO CH4BCOR: No bias correction information available!'
!  WRITE(nulout,*) '  Satid,sensor:',ksat,ksens
!  WRITE(nulout,*) '  No bias correction calculated.'
 IF (LHOOK) CALL DR_HOOK('CH4BCOR',1,ZHOOK_HANDLE)
 RETURN
ENDIF

!     2   Compute bias from model input
!         -----------------------------

IF(CH4BC_INFO(JCOR)%NPREDS > 0)THEN

  ALLOCATE(ZPREDS(CH4BC_INFO(JCOR)%NPREDS))
  ALLOCATE(LLGOOD_PREDS(CH4BC_INFO(JCOR)%NPREDS))
  LLGOOD_PREDS=.FALSE.

  DO JPRED = 1, CH4BC_INFO(JCOR)%NPREDS
    SELECT CASE (TRIM(CH4BC_INFO(JCOR)%PRED_NAME(JPRED)))
    CASE ('soe')
      IF( P_ZSOE /= RMDI )THEN
        ZPREDS(JPRED) = P_ZSOE
      ELSE
        WRITE(NULOUT,*) 'WARNING CH4BCOR: soe not avail.'
        WRITE(NULOUT,*) '  satid,sensor',CH4BC_INFO(JCOR)%SAT_ID,&
         & CH4BC_INFO(JCOR)%SENSOR  
        WRITE(NULOUT,*) '  No bias correction calculated.'
        DEALLOCATE(ZPREDS)
        IF (LHOOK) CALL DR_HOOK('CH4BCOR',1,ZHOOK_HANDLE)
        RETURN
      ENDIF
    CASE DEFAULT
      WRITE(NULOUT,*) 'WARNING CH4BCOR: Unimplemented predictor name: '//&
       & TRIM(CH4BC_INFO(JCOR)%PRED_NAME(JPRED))  
      WRITE(NULOUT,*) '  No bias correction calculated.'
      DEALLOCATE(ZPREDS)
      IF (LHOOK) CALL DR_HOOK('CH4BCOR',1,ZHOOK_HANDLE)
      RETURN
    END SELECT
  ENDDO

!     3   Apply correction
!         ----------------

  ZBIAS=0.0_JPRB
  WHERE(ZPREDS >= CH4BC_INFO(JCOR)%PRED_MIN .AND. &
     & ZPREDS <= CH4BC_INFO(JCOR)%PRED_MAX)  
    LLGOOD_PREDS = .TRUE.
  ELSEWHERE
    LLGOOD_PREDS = .FALSE.
  ENDWHERE

! Extract observation value
  DO JBODY= ROBODY%MLNKH2B(KOBS),ROBODY%MLNKH2B(KOBS+1)-1      ! loop body entries 
    IF(ROBODY%DATA(JBODY,ROBODY%VARNO_AT_BODY) == VARNO%HEIGHT_ASSIGNMENT_METHOD) THEN  ! Found ch4 datum
      IF(ROBODY%DATA(JBODY,ROBODY%OBSVALUE_AT_BODY) /= RMDI) THEN 
        ZVALUE = ROBODY%DATA(JBODY,ROBODY%OBSVALUE_AT_BODY)
      ELSE
        ZVALUE = 0.0_JPRB
      ENDIF
    ENDIF
  ENDDO

  IF (ANY(LLGOOD_PREDS)) THEN
    ZBIAS = CH4BC_INFO(JCOR)%COEF(0)* ZVALUE    &
     & + SUM(ZPREDS*CH4BC_INFO(JCOR)%COEF(1:CH4BC_INFO(JCOR)%NPREDS), &
     & MASK = LLGOOD_PREDS)  
  ELSE
    WRITE(NULOUT,*) 'INFO CH4BCOR: Outside valid range of predictors.'
    WRITE(NULOUT,*) '  No bias correction calculated.'
  ENDIF

!     4   Load biases into ODB
!         --------------------

  DO JBODY= ROBODY%MLNKH2B(KOBS),ROBODY%MLNKH2B(KOBS+1)-1      ! loop body entries 
    IF(ROBODY%DATA(JBODY,ROBODY%VARNO_AT_BODY) == VARNO%HEIGHT_ASSIGNMENT_METHOD) THEN  ! Found ch4 datum
      IF(ROBODY%DATA(JBODY,ROBODY%OBSVALUE_AT_BODY) /= RMDI) THEN 
        ROBODY%DATA(JBODY,ROBODY%BIASCORR_AT_BODY)= ZBIAS !Bias estimate
      ELSE
        ROBODY%DATA(JBODY,ROBODY%BIASCORR_AT_BODY)=RMDI
      ENDIF
    ENDIF
  ENDDO

!*    5   Tidy up
!         -------

  DEALLOCATE(ZPREDS)
  DEALLOCATE(LLGOOD_PREDS)
!ELSE
!  WRITE(nulout,*) 'CH4BCOR: No bias correction applied'
!  WRITE(nulout,*) '  satid,sensor',ch4bc_info(jcor)%sat_id,&
!    &                ch4bc_info(jcor)%sensor
ENDIF

IF (LHOOK) CALL DR_HOOK('CH4BCOR',1,ZHOOK_HANDLE)


END SUBROUTINE CH4BCOR
