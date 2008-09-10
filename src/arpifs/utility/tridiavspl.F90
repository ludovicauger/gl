SUBROUTINE TRIDIAVSPL(PM,PRHS,PSOL,KN,KSYS,KFIRST,KEND)

!**** *TRIDIAVSPL*   SOLVES A NUMBER OF TRIDIAGONAL LINEAR SYSTEMS

! ARGUMENTS
!            PM(KN,-1:1)   TRIDIAGONAL MATRIX OF THE SYSTEMS
!   PRHS(KSYS,KN)      RIGHT-HAND SIDES OF THE SYSTEMS. LOST IN EXECUTION
!            PSOL(KSYS,KN)      SOLUTIONS OF THE SYSTEMS
!            KN                 DIMENSION OF THE SYSTEMS
!            KSYS               NUMBER OF SYSTEMS TO BE SOLVED

!     Author.
!     -------
!        A. UNTCH based on TRIDIALCZ by OLIVIER TALAGRAND

!     Modifications.
!     --------------
!        Original : AUGUST 2001.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------  

! REMARK     FORTRAN MAY BE CONFUSING BECAUSE BOTH ARRAYS PRHS AND PSOL
!            ARE USED AS WORKING ARRAYS (LOOP 202)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSYS 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PM(KN,-1:1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRHS(KSYS,KN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSOL(KSYS,KN) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIRST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
INTEGER(KIND=JPIM) :: J, JS

REAL(KIND=JPRB) :: ZDEN
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!     1.   INITIALIZATIONS.
!          ----------------

!     1.1 FILL IN EXTREMITIES OF SECONDARY DIAGONALS
! This should be done when the matrix is setup!
!!PM(1,-1) = _ZERO_
!!PM(KN,1) = _ZERO_

!     ------------------------------------------------------------------

!     2.   ASCENDING LOOP.
!          ---------------

IF (LHOOK) CALL DR_HOOK('TRIDIAVSPL',0,ZHOOK_HANDLE)
DO JS = KFIRST,KEND
  PSOL(JS,1) = -PM(1,1)/PM(1,0)
  PRHS(JS,1) =  PRHS(JS,1)/PM(1,0)
ENDDO
DO J = 2,KN
  DO JS = KFIRST,KEND
    ZDEN = 1.0_JPRB/(PM(J,-1)*PSOL(JS,J-1) + PM(J,0))
    PSOL(JS,J) = -PM(J,1)*ZDEN
    PRHS(JS,J) = (PRHS(JS,J) - PRHS(JS,J-1)*PM(J,-1))*ZDEN
  ENDDO
ENDDO
!     ------------------------------------------------------------------

!     3.   DESCENDING LOOP.
!          ----------------

DO JS = KFIRST,KEND
  PSOL(JS,KN) = PRHS(JS,KN)
ENDDO
DO J = KN-1,1,-1
  DO JS = KFIRST,KEND
    PSOL(JS,J) = PRHS(JS,J) + PSOL(JS,J)*PSOL(JS,J+1)
  ENDDO
ENDDO
IF (LHOOK) CALL DR_HOOK('TRIDIAVSPL',1,ZHOOK_HANDLE)
END SUBROUTINE TRIDIAVSPL
