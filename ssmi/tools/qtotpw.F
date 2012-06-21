C....................................................................
C      
      SUBROUTINE QTOTPW ( JNPF, N, P, Q, TPWC )
C
C....................................................................
C     Author : L. Phalippou 25/01/94
C     Modified: E. Gerard   14/04/97 - Vectorization
C
C     compute the Total Precipitable Water from P,Q profile
C
C Input :
C   N : number of levels
C   P(*) : pressure levels ( mBar )
C   Q(*) : specific humidity (kg/kg)
C
C Output :
C   TPWC : total precipitable water content of the column ( kg/m2 )
C
      IMPLICIT NONE
C
C#include "dimens.h"
      INTEGER JNPF
      INTEGER N,I,IOBS
      REAL P(JNPF,N),Q(JNPF,N)
      REAL SUM,TPWC(JNPF)
      REAL G
      DATA G / 9.8 /
C......................................................................
C
      DO IOBS=1,JNPF
        SUM=0.
        DO I=1,N-1
          SUM=SUM+((Q(IOBS,I)+Q(IOBS,I+1))/2.)*
     .             (P(IOBS,I+1)-P(IOBS,I) )
        ENDDO    
C
C       factor 100. is because 1mB=100Pa
        TPWC(IOBS)=100.*SUM/G
      ENDDO
C
      RETURN
      END
