SUBROUTINE SPMCUF(YDGEOMETRY,YDSP)

! Purpose:
! --------
!   *SPMCUF*  - Filters ln P_s with a recursive high-pass filter
!               providing a diagnostic instantaneous field for 
!               monitoring the update frequency of the coupling files 
!               for ALADIN

! Interface:
! ----------
!   *CALL* *SPMCUF*

! Externals:
! ----------
!   None.

! Method:
! -------
!   See documentation.

! Reference:
! ----------
!   Mon. Wea. Rev., 132, 2130-2141

! Author:
! -------
!   01-Sep-2004 Piet Termonia                    *RMI Belgium*

! Modifications:
! --------------
!  O. Marsden  Sept 2016 : Removed use of SPA3
! End Modifications
!------------------------------------------------------------------

USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE FIELDS_MOD         , ONLY : FIELDS
USE PARKIND1           , ONLY : JPIM, JPRB
USE YOMCT3             , ONLY : NSTEP
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK
USE YOMMP0             , ONLY : MYSETV
USE YOMMCUF            , ONLY : NCUFNR, NCUFOR, RMCUFA, RMCUFB, RMCUFSP, RMCUFFP
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD,ASSIGNMENT(=)

IMPLICIT NONE

TYPE(GEOMETRY)      , INTENT(IN) :: YDGEOMETRY
TYPE(SPECTRAL_FIELD), INTENT(IN) :: YDSP
INTEGER(KIND=JPIM) :: JOR      ,JNR      ,JSP
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

!------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPMCUF',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NSPEC2=>YDDIM%NSPEC2, &
 & NBSETSP=>YDMP%NBSETSP)

IF (MYSETV /= NBSETSP) THEN
  IF (LHOOK) CALL DR_HOOK('SPMCUF',1,ZHOOK_HANDLE)
  RETURN
ENDIF

! 1. Filter
! ---------

DO JSP=1,NSPEC2
  RMCUFSP(JSP,0)=YDSP%SP(JSP)
ENDDO
IF (NSTEP > NCUFOR) THEN
  DO JNR=1,NCUFNR
    DO JSP=1,NSPEC2
      RMCUFFP(JSP,0,JNR)=RMCUFA(0,JNR)*RMCUFSP(JSP,0)
    ENDDO
    DO JOR=1,NCUFOR
      DO JSP=1,NSPEC2
        RMCUFFP(JSP,0,JNR)=RMCUFFP(JSP,0,JNR)         &
             & + RMCUFA(JOR,JNR)*RMCUFSP(JSP,JOR)     &
             & - RMCUFB(JOR,JNR)*RMCUFFP(JSP,JOR,JNR)
      ENDDO
    ENDDO
  ENDDO
ENDIF

! 2. Time shifting
! ----------------

DO JOR=NCUFOR,1,-1
  DO JSP=1,NSPEC2
    RMCUFSP(JSP,JOR)=RMCUFSP(JSP,JOR-1)
  ENDDO
ENDDO
DO JNR=1,NCUFNR
  DO JOR=NCUFOR,1,-1
    DO JSP=1,NSPEC2
      RMCUFFP(JSP,JOR,JNR)=RMCUFFP(JSP,JOR-1,JNR)
    ENDDO
  ENDDO
ENDDO

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SPMCUF',1,ZHOOK_HANDLE)

END SUBROUTINE SPMCUF
