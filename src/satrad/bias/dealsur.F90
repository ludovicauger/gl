SUBROUTINE DEALSUR

!**** *DEALSUR* - Deallocate SCCOEF

!     Purpose.
!     -------
!           Deallocate SCCOEF

!**   Interface.
!**   ---------
!**         DEALSUR is called from routine CNT1

!     Author.
!     -------
!        J. HAGUE *ECMWF*

!     Modifications.
!     --------------
!        Original :  07-Dec-2004

!------------------------------------------------------


USE PARKIND1  ,ONLY : JPRB, JPIM
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARAM_1DVAR, ONLY : JPTCHAN, JPSCAN, JBAND
USE COMSCOR, ONLY : SCCOEF
IMPLICIT NONE

INTEGER(KIND=JPIM) :: I,J,JJ
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('DEALSUR',0,ZHOOK_HANDLE)

DO I=1,JPTCHAN
  DO J=1,JPSCAN
    DO JJ=1,JBAND
      IF(ASSOCIATED(SCCOEF(I,J,JJ)%DATASO))  DEALLOCATE(SCCOEF(I,J,JJ)%DATASO)
    ENDDO
  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('DEALSUR',1,ZHOOK_HANDLE)
END SUBROUTINE DEALSUR

