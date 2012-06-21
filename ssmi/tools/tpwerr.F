C...................................................................
C
      SUBROUTINE TPWERR ( JNPF, LTEST, TPW, PRMISS, TPWERROR )
C
C...................................................................
C
C     Author   Elisabeth Gerard 11/03/97
C     Modified Elisabeth Gerard 14/04/97 - Vectorization
C     Modified Elisabeth Gerard 05/05/99 - Parameters in NAMTCWV
C
C     Compute the accuracy of 1dvar/regression TPW product 
C
C INPUT.
C ------
C     TPW      - total precipitable water (kg/m2)
C
C OUTPUT.
C -------
C     TPWERROR - estimate of TPW error (kg/m2)
C
C...................................................................
C
      USE YOMTCWV, ONLY : RA_TPW, RB_TPW, RC_TPW

      IMPLICIT NONE
C
C#include "dimens.h"
C
      INTEGER JNPF
      REAL TPW(JNPF),TPWERROR(JNPF)
      LOGICAL LTEST(JNPF)
      REAL PRMISS
      INTEGER IOBS
C
      DO IOBS=1,JNPF
      IF (LTEST(IOBS)) THEN
        IF (TPW(IOBS).NE.PRMISS) THEN
          TPWERROR(IOBS)=RA_TPW * 
     .        (TPW(IOBS)-RB_TPW) +
     .                   RC_TPW
        ELSE
          TPWERROR(IOBS)=PRMISS
        ENDIF
      ELSE
        TPWERROR(IOBS)=PRMISS
      ENDIF
      ENDDO
C
      RETURN
      END
