C...................................................................
C
      SUBROUTINE ALITPW ( JNPF, TB, LTEST, PRMISS, TPW )
C
C...................................................................
C
C     L. Phalippou 25/01/94
C     Compute the total precipitable water from Alishouse algorithm
C     SSM/I brightness temperatures are stored in the array TB(*)
C     which contains V19,H19,V22,V37,H37,V85,H85
C
C     E. Gerard 21/01/98
C     Correction of the Alishouse's formulation in function of the 
C     value itself (personal communication).
C     E. Gerard 28/07/98 
C     Vectorization
C
C...................................................................
C
      IMPLICIT NONE
C
      INTEGER JNPF,JCHAN
      PARAMETER(JCHAN=7)
      REAL    PRMISS,TPW2,TPW3
      REAL    TB(JNPF,JCHAN),SCREEN(JNPF)
      REAL    TPW(JNPF)
      INTEGER IQ(JNPF)
      INTEGER IOBS
      LOGICAL LTEST(JNPF)
C
      DO IOBS=1,JNPF
        IF (LTEST(IOBS)) THEN
C       Precipitation screening (Alishouse Wetnet TPW2)
        SCREEN(IOBS)=0.09920*TB(IOBS,5)-0.02727*TB(IOBS,4)-11.7939
        IF (SCREEN(IOBS).LE.0.) THEN
          IQ(IOBS)=0
          TPW(IOBS)=232.89393-0.369954*TB(IOBS,4)-0.148596*TB(IOBS,1)
     .        - 1.829125*TB(IOBS,3)+0.006193*(TB(IOBS,3)**2)
          TPW2=TPW(IOBS)**2   
          TPW3=TPW2*TPW(IOBS)
          TPW(IOBS)=2.191E-4*TPW3 - 0.01933*TPW2 + 1.507*TPW(IOBS) 
     .            - 3.75
        ELSE
          IQ(IOBS)=-1
          TPW(IOBS)=PRMISS
        ENDIF
C
        IF (TPW(IOBS).LT.0.) THEN
          IQ(IOBS)=-1
          TPW(IOBS)=PRMISS 
        ENDIF
C
C       Precipitation flag (Alishouse)
C       IF (IQ(IOBS).EQ.-1) THEN
C         Print*,'Rain Alishouse = true'
C       ELSE
C         Print*,'Rain Alishouse = false'
C       ENDIF
C
        ELSE
        TPW(IOBS)=PRMISS
        ENDIF
      ENDDO
C
      RETURN
      END
