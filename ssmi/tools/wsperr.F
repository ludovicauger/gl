C...................................................................
C
      SUBROUTINE WSPERR ( JNPF, LTEST, WSP, PRMISS, WSPERROR )
C
C...................................................................
C
C     Author   Elisabeth Gerard 05/05/1999
C
C     Compute the accuracy of 1dvar/regression WSP product 
C
C INPUT.
C ------
C     WSP      - surface (10 metre) wind speed (m/s)
C
C OUTPUT.
C -------
C     WSPERROR - estimate of WSP error (m/s)
C
C...................................................................
C
      USE YOMTCWV, ONLY : RA_WSP, RB_WSP, RC_WSP

      IMPLICIT NONE
C
C#include "dimens.h"
C
      INTEGER JNPF
      REAL WSP(JNPF),WSPERROR(JNPF)
      LOGICAL LTEST(JNPF)
      REAL PRMISS
      INTEGER IOBS
C
      DO IOBS=1,JNPF
      IF (LTEST(IOBS)) THEN
        IF (WSP(IOBS).NE.PRMISS) THEN
          WSPERROR(IOBS)=RA_WSP + 
     .                   RB_WSP * WSP(IOBS) +
     .                   RC_WSP * WSP(IOBS) * WSP(IOBS)
        ELSE
          WSPERROR(IOBS)=PRMISS
        ENDIF
      ELSE
        WSPERROR(IOBS)=PRMISS
      ENDIF
      ENDDO
C
      RETURN
      END
