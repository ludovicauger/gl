C....................................................................
C     
      SUBROUTINE GOOWIND ( JNPF, TB, LTEST, PRMISS, WS )
C
C....................................................................
C     L. Phalippou 25/01/94
C     E. Gerard    14/04/97 - Vectorisation
C     Compute the wind speed at 19.5m from Goodberlet algorithm
C     as modified in IEEE Trans. Geo. Rem. Sens. Sept92,v30,n5pp1076-77
C                               /////////////////////
C     SSM/I brightness temperatures are stored in the array TB(*)
C     which contains V19,H19,V22,V37,H37,V85,H85

C....................................................................
C
      IMPLICIT NONE
C
      INTEGER JNPF,JCHAN
      PARAMETER(JCHAN=7)
      REAL PRMISS
      REAL TB(JNPF,JCHAN),WS(JNPF),ALPHA(JNPF),DELTA37(JNPF)
      LOGICAL LTEST(JNPF)
      INTEGER IQ(JNPF)
      INTEGER IOBS
C
      DO IOBS=1,JNPF
      IF (LTEST(IOBS)) THEN
C       Precipitation screening 
        IQ(IOBS)=-1
        WS(IOBS)=-1
        DELTA37(IOBS)=TB(IOBS,4)-TB(IOBS,5)
        IF (DELTA37(IOBS).GT.55.)  THEN
          IQ(IOBS)=0
          WS(IOBS)=147.9+1.0969*TB(IOBS,1)-0.4555*TB(IOBS,3)
     .                    -1.76*TB(IOBS,4)+0.786*TB(IOBS,5)
          ALPHA(IOBS)=(30.7/DELTA37(IOBS))**4
          WS(IOBS)=(WS(IOBS)-18.56*ALPHA(IOBS))/(1.-ALPHA(IOBS))
        ENDIF
        IF (WS(IOBS).LT.0) THEN
          WS(IOBS)=-1
          IQ(IOBS)=-1
        ENDIF
        IF (IQ(IOBS).NE.0) WS(IOBS)=PRMISS
      ELSE
        WS(IOBS)=PRMISS
      ENDIF
      ENDDO
C
      RETURN
      END
