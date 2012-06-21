      	SUBROUTINE WENGCLW (JNPF,TB,LTEST,PRMISS,TPW1,TPW2,RLWP)
C
C       COMPUTE CLOUD LIQUID WATER PATH FROM WENG ET GRODY, JGR 1994
C       Modified Elisabeth Gerard 14/04/97 - Vectorization
C
C INPUT:
C       TB : SSM/I TB'S
C       TPW1: REGRESSION TOTAL WATER VAPOUR PATH
C       TPW2: MODEL TOTAL WATER VAPOUR PATH
C        
        IMPLICIT NONE
C
        INTEGER JNPF,JCHAN
        PARAMETER(JCHAN=7)
        REAL PRMISS
        REAL TB(JNPF,JCHAN),TBL(JNPF,JCHAN)
        REAL TPW1(JNPF),TPW2(JNPF),TPW(JNPF)
        LOGICAL LTEST(JNPF)
        INTEGER IOBS,I
        REAL RLWP19V(JNPF),RLWP37V(JNPF),RLWP85H(JNPF),RLWP(JNPF)
        REAL EPS(JNPF)
C        
C .................................................................
C
        DO IOBS=1,JNPF
        IF (LTEST(IOBS)) THEN
          IF (TPW1(IOBS).GT.0.) THEN
             TPW(IOBS)=TPW1(IOBS)
          ELSE
             TPW(IOBS)=TPW2(IOBS)
          ENDIF
          RLWP19V(IOBS)=-1.
          RLWP37V(IOBS)=-1.
          RLWP85H(IOBS)=-1.
          RLWP(IOBS)=-1.
          EPS(IOBS)=1.E-5        
C
          DO I=1,JCHAN
            IF ((290.-TB(IOBS,I)).LE.EPS(IOBS)) THEN
               RLWP(IOBS)=PRMISS
            ELSE
               TBL(IOBS,I)=LOG(290.-TB(IOBS,I))
            ENDIF
          ENDDO
C
          IF (RLWP(IOBS).NE.PRMISS) THEN
            RLWP19V(IOBS)=-2.70*(TBL(IOBS,1)-2.96-0.39*TBL(IOBS,3))
            RLWP37V(IOBS)=-1.15*(TBL(IOBS,4)-2.89-0.34*TBL(IOBS,3))
            RLWP85H(IOBS)=-0.42*(TBL(IOBS,7)+1.70-1.39*TBL(IOBS,3))
C
            IF (RLWP19V(IOBS).GT.0.6) THEN
              RLWP(IOBS)=RLWP19V(IOBS)
            ELSE IF (RLWP37V(IOBS).GE.0.2 .OR. TPW(IOBS).GE.30.) THEN
              RLWP(IOBS)=RLWP37V(IOBS)
            ELSE
              RLWP(IOBS)=RLWP85H(IOBS)
            ENDIF
C
            RLWP(IOBS)=MAX(RLWP(IOBS),0.)
          ENDIF

        ELSE
          
          RLWP(IOBS)=PRMISS

        ENDIF
        ENDDO
C
        RETURN          
        END
