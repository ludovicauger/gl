      SUBROUTINE RAINTMI(JNPF,TB,LTEST,PRMISS,RAIN)
C***********************************************************
C
C   RETRIEVAL OF RAIN POSSIBILITY 
C   USING TMI BRIGHTNESS TEMPERATURES
C   FROM BAUER
C
C   Modified V. MARECAL TO PLUG INTO DVSSMI & VECTORIZATION
C
C***********************************************************
C
C
      IMPLICIT NONE

      INTEGER JNPF,IOBS
      REAL TB(JNPF,9),RAIN(JNPF),PRMISS
      LOGICAL LTEST(JNPF)
   
C***************************************************
C     1. INITIALISATION
C***************************************************
      RAIN=0.

      DO IOBS=1,JNPF
        IF (LTEST(IOBS)) THEN
        
C 10 GHz v-pol should be smaller than 19 GHz v-pol
          IF (TB(IOBS,1) .GT. TB(IOBS,3)) RAIN(IOBS)= 1.
C 10 GHz: pol difference
	      IF (TB(IOBS,2) .GT. TB(IOBS,1)) RAIN(IOBS)= 1.
C 10 GHz vertical polarization
          IF (TB(IOBS,1) .LT. 150. .OR. TB(IOBS,1) .GT. 180.)
     .      RAIN(IOBS)= 1.
C 10 GHz horizontal polarization
          IF(TB(IOBS,2) .LT. 75. .OR. TB(IOBS,2) .GT. 110.)
     .      RAIN(IOBS)= 1.
C 19 GHz horizontal Polarization
          IF(TB(IOBS,4) .LT. 90. .OR. TB(IOBS,4) .GT. 175.) 
     .     RAIN(IOBS)= 1.
C 21 GHz vertical Polarization
          IF(TB(IOBS,5) .LT. 170. .OR. TB(IOBS,5) .GT. 255.)
     .      RAIN(IOBS)= 1.
C 19 GHz pol diff
	      IF(TB(IOBS,4) .GT. TB(IOBS,3)) RAIN(IOBS)= 1.
C 37 GHz pol diff
	      IF(TB(IOBS,7) .GT. TB(IOBS,6)) RAIN(IOBS)= 1.
C 37 GHz rain test (=25K)
	      IF((TB(IOBS,6) - TB(IOBS,7)) .LT. 40.) RAIN(IOBS)= 1.

        ELSE
          RAIN(IOBS)=PRMISS
        ENDIF
      ENDDO
    
      RETURN
      END

