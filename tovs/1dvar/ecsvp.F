      FUNCTION ECSVP(PTARG)
C  
C  FUNCTION TO COMPUTE SATURATED VAPOUR PRESSURE IN PASCALS 
C  THIS IS THE SAME AS THE IFS ROUTINE BASED ON THE SMITHSONIAN TABLE
C  BUT MADE STANDALONE FOR TOVSCODE
C  INPUT PTARG IS TEMPERATURE IN DEG K.
C
C  R.SAUNDERS MAR 97
C
      LOGICAL FIRST
      DATA FIRST/.TRUE./
      SAVE R1ES,R2ES,R3LES,RTT,R4LES,R3IES,R4IES,RTWAT,RTICE
      
C      
C...initialise all constants
C
      IF (FIRST) THEN
       RKBOL=1.380658E-23
       RNAVO=6.0221367E+23
       RMD=28.9644
       RMV=18.0153
       R=RNAVO*RKBOL
       RD=1000.*R/RMD
       RV=1000.*R/RMV
       RETV=RV/RD-1.
       R1ES=611.21
       R2ES=611.21*RD/RV
       R3LES=17.502
       R3IES=22.587
       R4LES=32.19
       R4IES=-0.7
       RTT=273.16
       RTWAT=RTT
       RTICE=RTT-23.
       FIRST = .FALSE.
      ENDIF
C     
      ECSVP = R1ES *
     S      (ALFA(PTARG)*EXP(R3LES*(PTARG-RTT)/(PTARG-R4LES))+
     S   (1.-ALFA(PTARG))*EXP(R3IES*(PTARG-RTT)/(PTARG-R4IES)))
C
      RETURN
      END
      FUNCTION ALFA(PTARG)
C      
C     ALFA is calculated to distinguish the three cases:
C
C                       ALFA=1            water phase
C                       ALFA=0            ice phase
C                       0 < ALFA < 1      mixed phase
C
      LOGICAL FIRST
      DATA FIRST/.TRUE./
      SAVE RTWAT,RTICE
C      
C...initialise all constants
C
      IF (FIRST) THEN
       RTT=273.16
       RTWAT=RTT
       RTICE=RTT-23.
       FIRST = .FALSE.
      ENDIF
C           
      ALFA = MIN(1.,((MAX(RTICE,MIN(RTWAT,PTARG))-RTICE)
     S  /(RTWAT-RTICE))**2) 
      RETURN
      END
