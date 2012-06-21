
       SUBROUTINE RAINBS (JNPF,TB,LTEST,PRMISS,RAIN)
C*************************************************************
C
C     RETRIEVAL OF SURFACE RAINRATE OVER OPEN OCEAN ONLY
C     FROM SSM/I BRIGHTNESS TEMPERATURES
C     FROM BAUER AND SCHLUESSEL (1993)
C
C     Modified V. MARECAL TO PLUG INTO DVSSMI & VECTORIZATION
C
C**************************************************************
C
C
       IMPLICIT NONE
       
       REAL WATERL2,RAIN1,PRMISS
       PARAMETER (WATERL2=0.03)
       PARAMETER (RAIN1=0.30)
       INTEGER JNPF
       REAL TB(JNPF,7),RAIN(JNPF),WATER(JNPF,3)
       REAL CRAIN(0:5)
       LOGICAL LTEST(JNPF)
       INTEGER IOBS
       
       DATA CRAIN/ 0.1745 e+02, -0.1761 e+11, -0.5700 e-01, 
     +               0.1404 e+06, -0.1188 e-06,  0.1944 e-03 / 
       
C****************************************************************
C      1. INITIALISATION
C****************************************************************

       RAIN=0.
       WATER=0.
       
C****************************************************************
C      2. CLOUD PARAMETERS
C****************************************************************

       CALL PARCLOUD(JNPF,TB,WATER)
       
C****************************************************************
       
C****************************************************************
C      3. RAIN CALCULATION
C****************************************************************
   
       DO IOBS=1,JNPF
         IF(LTEST(IOBS)) THEN
         
           IF(WATER(IOBS,3).GE.WATERL2) THEN
             RAIN(IOBS)= CRAIN(0) 
     +                 + CRAIN(1)/(TB(IOBS,1)**4)
     +                 + CRAIN(2)*TB(IOBS,3)
     +                 + CRAIN(3)/(TB(IOBS,2)**2)
     +                 + CRAIN(4)*(TB(IOBS,1)-TB(IOBS,2))**4
     +                 + CRAIN(5)*(TB(IOBS,3)-TB(IOBS,6))**2
             IF(RAIN(IOBS).GT.20.) RAIN(IOBS)=20.
             IF(RAIN(IOBS).LT.-20.) RAIN(IOBS)=-20.
             RAIN(IOBS)=10.**RAIN(IOBS)
             IF(RAIN(IOBS).LE.RAIN1) RAIN(IOBS)=0.
           ENDIF
         ELSE
           RAIN(IOBS)=PRMISS
         ENDIF
       ENDDO  
       
       RETURN
       END
 
C***************************************************************      
       SUBROUTINE PARCLOUD(JNPF,TB,WATER)
C***************************************************************
    
       IMPLICIT NONE
          
       INTEGER JNPF
       REAL TB(JNPF,7),WATER(JNPF,3)
 
       REAL CWVP(0:2),CIWP(0:5),CTWP(0:4)
       INTEGER IOBS
       
       DATA CWVP /  0.5728 e+02, -0.8445 e-01, -0.8839 e+01 / 
       DATA CIWP   / 0.3228 e+02, -0.3846 e+06, -0.1063 e+00, 
     +               0.9404 e-02,  0.7608 e-01, -0.1243 e+00 / 
       DATA CTWP  /  0.8124 e+00, -0.6779 e+05, -0.8733 e-03, 
     +               0.1734 e-01, -0.7193 e-04 /
       
       DO IOBS=1,JNPF
         IF (TB(IOBS,3) .LT. 300.0) THEN 
           WATER(IOBS,1) = CWVP(0) + CWVP(1) * TB(IOBS,1) 
     +                + CWVP(2) * log (300.0 - TB(IOBS,3))
         ENDIF 
 
           WATER(IOBS,2) = CIWP(0) + CIWP(1) / (TB(IOBS,3)**2) 
     +                + CIWP(2) *  TB(IOBS,7) 
     +                + CIWP(3) * (TB(IOBS,1) - TB(IOBS,5)) 
     +                + CIWP(4) * (TB(IOBS,3) - TB(IOBS,6)) 
     +                + CIWP(5) * (TB(IOBS,3) - TB(IOBS,7)) 
 
           WATER(IOBS,3) = CTWP(0) + CTWP(1) / (TB(IOBS,5)**2) 
     +                + CTWP(2) * (TB(IOBS,1) - TB(IOBS,3))**2 
     +                + CTWP(3) * (TB(IOBS,3) - TB(IOBS,5)) 
     +                + CTWP(4) * (TB(IOBS,5) - TB(IOBS,7))**2 
     
       IF(WATER(IOBS,2).GT. 20.) WATER(IOBS,2)= 20. 
       IF(WATER(IOBS,2).LT.-20.) WATER(IOBS,2)=-20. 
       IF(WATER(IOBS,3).GT. 20.) WATER(IOBS,3)= 20. 
       IF(WATER(IOBS,3).LT.-20.) WATER(IOBS,3)=-20. 

       WATER(IOBS,2) = 10.**WATER(IOBS,2) 
       WATER(IOBS,3) = 10.**WATER(IOBS,3)
 
       ENDDO 
       
       RETURN
       END

       SUBROUTINE RAINBS_85 (JNPF,TB,LTEST,PRMISS,RAIN)
C*************************************************************
C
C     RETRIEVAL OF SURFACE RAINRATE OVER OPEN OCEAN ONLY
C     FROM SSM/I BRIGHTNESS TEMPERATURES W/O 85 GHZ CHANNELS
C     FROM BAUER AND SCHLUESSEL (1993)
C
C     Modified V. MARECAL TO PLUG INTO DVSSMI & VECTORIZATION
C
C**************************************************************
C
C
       IMPLICIT NONE
       
       REAL RAIN1,PRMISS
       PARAMETER (RAIN1=0.50)
       INTEGER JNPF
       REAL TB(JNPF,7),RAIN(JNPF),WATER(JNPF,3)
       REAL CRAIN(0:5)
       LOGICAL LTEST(JNPF)
       INTEGER IOBS
       
       DATA CRAIN/ 0.1466 e+02, -0.7488 e+10, -0.4503 e-01, 
     +             0.5064 e+05, -0.5990 e+05, -0.1172 e-03 / 
       
C****************************************************************
C      1. INITIALISATION
C****************************************************************

c       RAIN=0.
              
C****************************************************************
       
C****************************************************************
C      2. RAIN CALCULATION
C****************************************************************
   
       DO IOBS=1,JNPF
         IF(LTEST(IOBS)) THEN         
            RAIN(IOBS)= CRAIN(0) 
     +                + CRAIN(1)/(TB(IOBS,1)**4)
     +                + CRAIN(2)*TB(IOBS,3)
     +                + CRAIN(3)/(TB(IOBS,2)**2)
     +                + CRAIN(4)/(TB(IOBS,5)**2)
     +                + CRAIN(5)*(TB(IOBS,4)-TB(IOBS,2))**2
            IF(RAIN(IOBS).GT.20.) RAIN(IOBS)=20.
            IF(RAIN(IOBS).LT.-20.) RAIN(IOBS)=-20.
            RAIN(IOBS)=10.**RAIN(IOBS)
            IF(RAIN(IOBS).LE.RAIN1) RAIN(IOBS)=0.
         ELSE
           RAIN(IOBS)=PRMISS
         ENDIF
       ENDDO  
       
       RETURN
       END


