C....................................................................
C      
      SUBROUTINE QTOTPWL ( N, ITOP, IBOT, P, Q, TPWC )
C
C....................................................................
C     Author : L. Phalippou 23/11/94
C     Modified: E. Gerard   14/04/97 - Vectorization
C
C     compute the Total Precipitable Water from P,Q profile
C
C Input :
C   N : number of levels
C   ITOP : First level to take
C   IBOT : Last level to take
C   P(*) : pressure levels ( mBar )
C   Q(*) : specific humidity (kg/kg)
C
C Output :
C   TPWC : total precipitable water content of the column ( kg/m2 )
C
      IMPLICIT NONE
C
C#include "dimens.h"
C
      INTEGER JNPF
      PARAMETER(JNPF=1)
      INTEGER N,I,IOBS
      REAL P(JNPF,N),Q(JNPF,N)
      REAL SUM(JNPF),TPWC(JNPF)
      REAL G
      INTEGER ITOP,IBOT
      DATA G / 9.8 /
C......................................................................
C
      DO IOBS=1,JNPF
        SUM(IOBS)=0.
        DO I=ITOP,IBOT-1
          SUM(IOBS)=SUM(IOBS)+((Q(IOBS,I)+Q(IOBS,I+1))/2.)*
     .                         (P(IOBS,I+1)-P(IOBS,I))
        ENDDO
C
C       factor 100. is because 1mB=100Pa
        TPWC(IOBS)=100.*SUM(IOBS)/G
      ENDDO
C
      RETURN
      END
