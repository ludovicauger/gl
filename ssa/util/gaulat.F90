SUBROUTINE GAULAT(PA)
#include "tsmbkind.h"

USE yomiod, only : nout, nstderr

!**** *GAUAW* - COMPUTE ABSCISSAS AND WEIGHTS FOR *GAUSSIAN INTEGRATION.

!     PURPOSE.
!     --------

!          *GAUAW* IS CALLED TO COMPUTE THE ABSCISSAS AND WEIGHTS REQUIR
!     TO PERFORM *GAUSSIAN INTEGRATION.

!**   INTERFACE.
!     ----------

!          *CALL* *GAUAW(PA,PW,K)*

!               *PA*     - ARRAY, LENGTH AT LEAST *K,* TO RECEIVE ABSCIS
!                          ABSCISSAS.
!               *PW*     - ARRAY, LENGTH AT LEAST *K,* TO RECEIVE
!                          WEIGHTS.

!     METHOD.
!     -------

!     -------

!          THE ZEROS OF THE *BESSEL FUNCTIONS ARE USED AS STARTING
!     APPROXIMATIONS FOR THE ABSCISSAS. NEWTON ITERATION IS USED TO
!     IMPROVE THE VALUES TO WITHIN A TOLERANCE OF *EPS.*

!     EXTERNAL.
!     ---------

!          *BSSLZR* - ROUTINE TO OBTAIN ZEROS OF *BESSEL FUNCTIONS.

!     REFERENCE.
!     ----------



!     implicit real (a-h,o-z)

IMPLICIT NONE


!--      DIMENSION PA(K),PW(K)
REAL_B,   intent(out) :: PA(:)


! === END OF INTERFACE BLOCK ===
INTERFACE
#include "bsslzr.h"
END INTERFACE

INTEGER_M :: K, KK, IS, ITER, N, L
REAL_B :: EPS, C, FK, XZ, FN, PKM1, PKM2, PK, PKMRK, SP, AVSP

DATA EPS/1.D-14/

!     ------------------------------------------------------------------

!*         1.     SET CONSTANTS AND FIND ZEROS OF BESSEL FUNCTION.
!                 --- --------- --- ---- ----- -- ------ ---------


K = size(PA)
write(NOUT,*)'GAULAT: K=',K

100 CONTINUE
C=(_ONE_-(_TWO_/3.14159265358979_JPRB)**2)*0.25_JPRB
FK=K
KK=K/2
CALL BSSLZR(PA,KK)

DO 290 IS=1,KK
  XZ=COS(PA(IS)/SQRT((FK+_HALF_)**2+C))
!*                 GIVING THE FIRST APPROXIMATION FOR *XZ.*
  ITER=0

!     ------------------------------------------------------------------

!*         2.     COMPUTE ABSCISSAS AND WEIGHTS.
!                 ------- --------- --- -------

  200 CONTINUE

!*         2.1     SET VALUES FOR NEXT ITERATION.
  210 CONTINUE
  PKM2=_ONE_
  PKM1=XZ
  ITER=ITER+1
  IF(ITER > 10) GO TO 300

!*         2.2     COMPUTATION OF THE *LEGENDRE POLYNOMIAL.
  220 CONTINUE

  DO 222 N=2,K
    FN=N
    PK=((_TWO_*FN-_ONE_)*XZ*PKM1-(FN-_ONE_)*PKM2)/FN
    PKM2=PKM1
    PKM1=PK
  222 CONTINUE

  PKM1=PKM2
  PKMRK=(FK*(PKM1-XZ*PK))/(_ONE_-XZ**2)
  SP=PK/PKMRK
  XZ=XZ-SP
  AVSP=ABS(SP)
  IF(AVSP > EPS) GO TO 210

!*         2.3     ABSCISSAS AND WEIGHTS.
  230 CONTINUE
  PA(IS)=XZ
!--      PW(IS)=(2.*(1.-XZ**2))/(FK*PKM1)**2

!*         2.4     ODD *K* COMPUTATION OF WEIGHT AT THE EQUATOR.
  240 CONTINUE
  IF (K /= KK*2) THEN
    PA(KK+1)=_ZERO_
    PK=_TWO_/FK**2

    DO 242 N=2,K,2
      FN=N
      PK=PK*FN**2/(FN-_ONE_)**2
    242 CONTINUE

!--         PW(KK+1)=PK
  ELSE

!*         2.5     USE SYMMETRY TO OBTAIN REMAINING VALUES.

    250 CONTINUE

    DO 252 N=1,KK
      L=K+1-N
      PA(L)=-PA(N)
!--         PW(L)=PW(N)
    252 CONTINUE

  ENDIF
290 CONTINUE

RETURN

!     ------------------------------------------------------------------

!*         3.     ERROR PROCESSING.
!                 ----- -----------

300 CONTINUE
WRITE(nstderr,9901)
9901 FORMAT(//,'  GAUAW FAILED TO CONVERGE AFTER 10 ITERATIONS.')
STOP

!     ------------------------------------------------------------------

END SUBROUTINE GAULAT
