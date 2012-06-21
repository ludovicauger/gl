SUBROUTINE TRIDIAVSPL(PM,PRHS,PSOL,KN,KSYS,KFIRST,KEND)

!**** *TRIDIAVSPL*   SOLVES A NUMBER OF TRIDIAGONAL LINEAR SYSTEMS

! ARGUMENTS
!            PM(KN,-1:1)   TRIDIAGONAL MATRIX OF THE SYSTEMS
!   PRHS(KSYS,KN)      RIGHT-HAND SIDES OF THE SYSTEMS. LOST IN EXECUTION
!            PSOL(KSYS,KN)      SOLUTIONS OF THE SYSTEMS
!            KN                 DIMENSION OF THE SYSTEMS
!            KSYS               NUMBER OF SYSTEMS TO BE SOLVED
!

!     Author.
!     -------
!        A. UNTCH based on TRIDIALCZ by OLIVIER TALAGRAND

!     Modifications.
!     --------------
!        Original : AUGUST 2001.
!     ------------------------------------------------------------------  


! REMARK     FORTRAN MAY BE CONFUSING BECAUSE BOTH ARRAYS PRHS AND PSOL
!            ARE USED AS WORKING ARRAYS (LOOP 202)


#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KEND
INTEGER_M :: KFIRST
INTEGER_M :: KN
INTEGER_M :: KSYS

REAL_B :: PM(KN,-1:1),PRHS(KSYS,KN),PSOL(KSYS,KN)

!     LOCAL INTEGER SCALARS
INTEGER_M :: J, JS

!     LOCAL REAL SCALARS
REAL_B :: ZDEN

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

DO JS = KFIRST,KEND
  PSOL(JS,1) = -PM(1,1)/PM(1,0)
  PRHS(JS,1) =  PRHS(JS,1)/PM(1,0)
ENDDO
DO J = 2,KN
  DO JS = KFIRST,KEND
    ZDEN = _ONE_/(PM(J,-1)*PSOL(JS,J-1) + PM(J,0))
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
RETURN
END SUBROUTINE TRIDIAVSPL
