C...................................................................
C
      SUBROUTINE ALICLW ( TB, CLW1, CLW2, CLW3, CLW4, IQ )
C
C...................................................................
C
C     L. Phalippou 01/03/94
C     E. Gerard    14/04/97 - Vectorization
C
C     Compute the cloud liquid content from Alishouse algorithm
C     SSM/I brightness temperatures are stored in the array TB(*)
C     which contains V19,H19,V22,V37,H37,V85,H85
C
C IQ: Quality control  -1:precipitation(no retrieval)
C                       0:OK
C                       1: CLW1<0 and no precip
C...................................................................
C
      IMPLICIT NONE
C      
C#include "dimens.h"
C
      INTEGER JNPF,JCHAN
      PARAMETER(JNPF=1,JCHAN=7)
      REAL TB(JNPF,JCHAN),SCREEN(JNPF)
      REAL CLW1(JNPF),CLW2(JNPF),CLW3(JNPF),CLW4(JNPF)
      INTEGER IQ(JNPF)
      INTEGER IOBS
C
      DO IOBS=1,JNPF
        CLW1(IOBS)=0.
        CLW2(IOBS)=0.
        CLW3(IOBS)=0.
        CLW4(IOBS)=0.
C      
C       Precipitation screening (Alishouse Wetnet TPW2)
        SCREEN(IOBS)=0.09920*TB(IOBS,5)-0.02727*TB(IOBS,4)-11.7939
        IF (SCREEN(IOBS).LE.0.) THEN
          IQ(IOBS)=0
        ELSE
          IQ(IOBS)=-1
          GOTO 9999 
        ENDIF
C
        CLW1(IOBS)=1.5817E-3*TB(IOBS,1)+5.8075E-3*TB(IOBS,2)
     .            -5.6345E-3*TB(IOBS,3)+2.0097E-2*TB(IOBS,4)
     .            -7.2000E-4*TB(IOBS,5)-2.7658E-3*TB(IOBS,7)
     .            -3.31378
C     
        CLW2(IOBS)=6.0257E-3*TB(IOBS,2)-4.8803E-3*TB(IOBS,3)
     .            +1.9595E-2*TB(IOBS,4)-3.0107E-3*TB(IOBS,7)
     .            -3.14559
C
        CLW3(IOBS)=8.4333E-3*TB(IOBS,2)-7.5959E-3*TB(IOBS,3)
     .            +2.0131E-2*TB(IOBS,4)-5.3066E-4*TB(IOBS,5)
     .            -2.838179
C
        CLW4(IOBS)=1.18122E-2*TB(IOBS,4)-2.45276
C
        IF (CLW1(IOBS).LT.0.) IQ(IOBS)=1
      ENDDO
C
9999  CONTINUE      
      RETURN
      END
