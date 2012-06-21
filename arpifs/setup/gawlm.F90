SUBROUTINE GAWLM(PL,DDL,PW,PEPS,KN,KQUAD,KITER,PMOD)

!**** *GAWLM* - Multi tasking interface to GAWL

!     Purpose.
!     --------
!        Multi tasking interface to GAWL

!**   Interface.
!     ----------
!        *CALL* *GAWLM()

!        Explicit arguments :
!        --------------------

! PL(KN)    Gaussian latitude
! DDL(KN)   Gaussian latitude in double precision
! PW        Gaussian weight
! PEPS      0 of the machine
! KN        Truncation
! KQUAD     Quadrature
! KITER(KN) Number of iterations
! PMOD(KN)  Last modification

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   GAWL  - Computes Gaussian latitudes and weights
!     ----------   INCINT - increment integer under lock

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-12-19
!        Ryad El Khatib    : 94-04-20 Remove unused comdecks pardim and yomdim
!     ------------------------------------------------------------------

#include "tsmbkind.h"
#include "hugekind.h"

USE YOMCT0   , ONLY : LMLTSK
USE YOMMUL   , ONLY : M


IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: INCINT



!     DUMMY INTEGER SCALARS
INTEGER_M :: KN
INTEGER_M :: KQUAD

!     DUMMY REAL SCALARS
REAL_B :: PEPS


REAL_B :: PL(KN),PW(KN),PMOD(KN)
INTEGER_M :: KITER(KN)
REAL_H :: DDL(KN)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JGL, IGL, INS2

!     ------------------------------------------------------------------

!*       1.    LOOP OVER rows of latitude.
!              ---------------------------

INS2=KN/2+MOD(KN,2)
IF( LMLTSK )THEN
  100 CONTINUE
  IGL=INCINT(M,1)
  IF(IGL <= INS2) THEN
    CALL GAWL(PL(IGL),DDL(IGL),PW(IGL),PEPS,KN,KQUAD,KITER(IGL),PMOD(IGL))
    GO TO 100
  ENDIF
ELSE
!$OMP PARALLEL DO PRIVATE(JGL)
  DO JGL=1,INS2
    CALL GAWL(PL(JGL),DDL(JGL),PW(JGL),PEPS,KN,KQUAD,KITER(JGL),PMOD(JGL))
  ENDDO
!$OMP END PARALLEL DO
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GAWLM
