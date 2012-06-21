       SUBROUTINE RAINOB(JNPF,TB,LTEST,PRMISS,ISFC,RAIN,SI85)
C***********************************************************************
C
C     VERSION - 3.0     DATE - 2/25/97  PROGRAMMER - R.FERRARO (NOAA/ORA)
C                       [INCLUDES EMISSION OVER OCEAN]
C
C     Modified E.Gerard 09/01/98: new interface & vectorization
C
C     FUNCTION - TO GENERATE OCEANIC RAIN RATES FROM SSMI CHANNELS
C                1,3,4 AND 6 (19V, 22V, 37V, AND 85 V) BRIGHT. TEMPS.
C
C     CALLING SEQUENCE PARAMETERS
C       VARIABLE        TYPE    I/O             FUNCTION
C       --------        ----    ---             --------
C       T1              R*4     I       SSM/I CHANNEL 1 BRIGHT. TEMP
C       T3              R*4     I       SSM/I CHANNEL 3   "      "
C       T4              R*4     I       SSM/I CHANNEL 4   "      "
C       T6              R*4     I       SSM/I CHANNEL 6   "      "
C       ISFC            I*4     I       POSSIBLE ICE FLAG (=4)
C       RAIN            R*4      O      RAIN RATE (MM/HR)
C
C     SUBROUTINES CALLED - NONE
C
C***********************************************************************
C
      IMPLICIT NONE
C
      INTEGER RT,JNPF
      PARAMETER(RT=285)
      REAL PRMISS
      REAL TB(JNPF,7),TT(JNPF)
      REAL T1(JNPF),T3(JNPF),T4(JNPF),T6(JNPF)
      REAL SI85(JNPF),RAIN(JNPF)
      LOGICAL LTEST(JNPF)
      INTEGER ISFC,IOBS
      REAL Q19,Q37

      DO IOBS=1,JNPF
      IF (LTEST(IOBS)) THEN
C
C     COMPUTE 85 GHZ SCATTERING INDEX DEVELOPED FOR OCEANIC USE ONLY
C
        T1(IOBS)=TB(IOBS,1)
        T3(IOBS)=TB(IOBS,3)
        T4(IOBS)=TB(IOBS,4)
        T6(IOBS)=TB(IOBS,6)
C
        IF (T1(IOBS).GE.100 .AND. T1(IOBS).LE.300 .AND.
     .      T6(IOBS).GE. 80 .AND. T6(IOBS).LE.300       ) THEN
          SI85(IOBS)=-174.4+0.715*T1(IOBS)+2.439*T3(IOBS)
     .               -0.00504*T3(IOBS)*T3(IOBS)-T6(IOBS)
          RAIN(IOBS)=0.
C
C     COMPUTE PARAMETERS USED FOR SEA-ICE FILTERS
C
          TT(IOBS)=44+0.85*T1(IOBS)
C
C     IF SI85 IS 10 OR GREATER, RAIN OR SEA-ICE IS PRESENT
C     COMPUTE RAIN RATE AND CHECK FOR SEA-ICE
C
          IF (SI85(IOBS).GE.10) THEN
C           RAIN(IOBS)=0.00115*SI85(IOBS)**2.16832
            RAIN(IOBS)=0.00188*SI85(IOBS)**2.034
            IF (ISFC.EQ.4) THEN
              IF (T3(IOBS).LE.TT(IOBS)) RAIN(IOBS)=0.
              IF (T3(IOBS).GT.264. .AND.
     .           (T3(IOBS)-T1(IOBS)).LT.2) RAIN(IOBS)=0.
            END IF
          ELSE
C
C     NOW, CHECK FOR EMISSION COMPONENT IF NO SCATTERING FOUND
C
            Q19=0.0
            Q37=0.0
            IF (T1(IOBS).LT.RT .AND. T3(IOBS).LT.RT) THEN
              Q19=-2.70*(      ALOG(290-T1(IOBS))-2.84
     .                   -0.40*ALOG(290-T3(IOBS))     )
            ENDIF
            IF (Q19.GE.0.60) THEN
              RAIN(IOBS)=0.001707*(Q19*100)**(1.7359)
            ELSE
              IF (T4(IOBS).LT.RT .AND. T3(IOBS).LT.RT) THEN
                Q37=-1.15*(      ALOG(290-T4(IOBS))-2.99
     .                     -0.32*ALOG(290-T3(IOBS))     )
              ENDIF
              IF (Q37.GE.0.20) THEN
                RAIN(IOBS)=0.001707*(Q37*100)**(1.7359)
              ENDIF
            ENDIF
          ENDIF
C
C     CONVERSION FROM SI85 TO RAINRATE USES A POWER-FIT..THIS
C     RELATIONSHIP INCREASES RAPIDLY FOR EXTREME RAIN EVENTS,
C     SO WE MAXIMIZE RAIN RATE TO 35 MM/HR.
C
          IF(RAIN(IOBS).GT.35.0) RAIN(IOBS)=35.0
C
        ELSE
C
          SI85(IOBS)=PRMISS
          RAIN(IOBS)=PRMISS
C
        END IF

      ELSE
  
          SI85(IOBS)=PRMISS
          RAIN(IOBS)=PRMISS

      ENDIF
      ENDDO
C
      RETURN
      END
C
      SUBROUTINE RAINLB(T1,T2,T3,T6,RAIN)
C***********************************************************************
C
C     NAME - RAINLB
C
C     LANGUAGE - VSFORT         TYPE - SUBROUTINE
C
C     VERSION - 1.0     DATE - 1/26/94  PROGRAMMER - R.FERRARO (NOAA/SRL)
C     Modified E.Gerard 14/04/97: vectorization
C
C     FUNCTION - TO GENERATE LAND RAIN RATES
C                FROM SSMI CHANNELS 1,2,3,4, AND 6 (19V, 19H, 22V, 37V,
C                AND 85 V) BRIGHTNESS TEMPS.
C
C     CALLING SEQUENCE PARAMETERS
C       VARIABLE        TYPE    I/O             FUNCTION
C       --------        ----    ---             --------
C        T1             R*4     I       SSM/I CHANNEL 1 BRIGHT. TEMP
C        T2             R*4     I       SSM/I CHANNEL 2   "      "
C        T3             R*4     I       SSM/I CHANNEL 3   "      "
C        T6             R*4     I       SSM/I CHANNEL 6   "      "
C       RAIN            R*4      O      RAIN RATE (MM/HR)
C
C     SUBROUTINES CALLED - NONE
C
C***********************************************************************
C
      IMPLICIT NONE
C
C#include "dimens.h"
C
      INTEGER JNPF
      PARAMETER(JNPF=1)
      REAL T1(JNPF),T2(JNPF),T3(JNPF),T6(JNPF),RAIN(JNPF)
      REAL TT(JNPF)
      REAL PD19(JNPF),SI85(JNPF)
      INTEGER IOBS
C
      DO IOBS=1,JNPF
        RAIN(IOBS)=0.
C
C       CHECK FOR RAIN
C       COMPUTE 85 GHZ SCATTERING INDEX..IF GREATER THAN 10, RAIN POSSIBLE
C
        IF (T1(IOBS).GE.100 .AND. T1(IOBS).LE.300 .AND.
     .      T6(IOBS).GE. 80 .AND. T6(IOBS).LE.300       ) THEN
C
          SI85(IOBS)= 451.9-0.44*T1(IOBS)-1.775*T3(IOBS)
     .               +0.00574*T3(IOBS)*T3(IOBS)-T6(IOBS)
C
          IF (SI85(IOBS).GE.10.) THEN
C
            RAIN(IOBS)=0.00513*SI85(IOBS)**1.9468
C
C           TESTS FOR SNOW COVER
C
            TT(IOBS)=175+0.49*T6(IOBS)
            IF (T3(IOBS).LT.264. .AND. T3(IOBS).LT.TT(IOBS))
     .                                                 RAIN(IOBS)=0
C
C           TESTS FOR DESERT
C
            PD19(IOBS)=T1(IOBS)-T2(IOBS)
            IF(PD19(IOBS).GT.20.)                      RAIN(IOBS)=0
C
C           TESTS FOR SEMI-ARID REGIONS
C
            IF(T6(IOBS).GT.253. .AND. PD19(IOBS).GT.7) RAIN(IOBS)=0
C
          ELSE
C
            RAIN(IOBS)=0.
C
          END IF
C
C         CONVERSION FROM SI85 TO RAINRATE USES A POWER-FIT..THIS
C         RELATIONSHIP INCREASES RAPIDLY FOR EXTREME RAIN EVENTS,
C         SO WE MAXIMIZE RAIN RATE TO 35 MM/HR.
C
          IF(RAIN(IOBS).GT.35.0)                     RAIN(IOBS)=35.0
C
        ELSE
C
        RAIN(IOBS)=-999.0
C
        END IF
      ENDDO
C
      RETURN
      END
C
      SUBROUTINE SNOWB(T1,T2,T3,T4,T6,RLAT,RLON,SNOW)
C***********************************************************************
C
C     NAME - SNOWB
C
C     LANGUAGE - VSFORT         TYPE - SUBROUTINE
C
C     VERSION - 1.0     DATE - 1/26/94  PROGRAMMER - R.FERRARO (NOAA/SRL)
C     Modified E.Gerard 14/04/97: vectorization
C
C     FUNCTION - TO GENERATE SNOW SCATTERING INDEX
C                FROM SSMI CHANNELS 1,2,3,4, AND 6 (19V, 19H, 22V, 37V,
C                AND 85 V) BRIGHTNESS TEMPS.
C
C     CALLING SEQUENCE PARAMETERS
C       VARIABLE        TYPE    I/O             FUNCTION
C       --------        ----    ---             --------
C        T1             R*4     I       SSM/I CHANNEL 1 BRIGHT. TEMP(19V)
C        T2             R*4     I       SSM/I CHANNEL 2   "      "  (19H)
C        T3             R*4     I       SSM/I CHANNEL 3   "      "  (22V)
C        T4             R*4     I       SSM/I CHANNEL 4   "      "  (37V)
C        T6             R*4     I       SSM/I CHANNEL 6   "      "  (85V)
C       RLAT            R*4     I       LATITUDE OF OBSERVATION
C                                       (DEG N ARE POSITIVE)
C       RLON            R*4     I       LONGITUDE OF OBSERVATION
C                                       (DEG E ARE POSITIVE)
C       SNOW            R*4      O      SNOW SCATTERING INDEX
C
C     SUBROUTINES CALLED - NONE
C
C***********************************************************************
C
      IMPLICIT NONE
C
C#include "dimens.h"
C
      INTEGER JNPF
      PARAMETER(JNPF=1)
      REAL T1(JNPF),T2(JNPF),T3(JNPF),T4(JNPF),T6(JNPF)
      REAL RLAT(JNPF),RLON(JNPF),SNOW(JNPF)
      REAL SC37(JNPF),SCAT(JNPF),TT(JNPF)
      REAL PD19(JNPF),SCX(JNPF)
      INTEGER IOBS
C
      DO IOBS=1,JNPF
        SNOW(IOBS)=0.
C
C     CHECK FOR SNOW.
C
C     COMPUTE 37 AND 85 GHZ SNOW SCATTERING INDICIES
C
        SC37(IOBS)=T1(IOBS)-T4(IOBS)
        SCAT(IOBS)=T3(IOBS)-T6(IOBS)
        IF(SC37(IOBS) .GT. SCAT(IOBS)) SCAT(IOBS)=SC37(IOBS)
C
C       IF INDEX IS GREATER THAN 0, THEN SNOW IS POSSIBLE
C       PROCEED FURTHER TO REMOVE FALSE SIGNATURES
C
        IF(SCAT(IOBS) .GT. 5.) THEN
          SNOW(IOBS)=SCAT(IOBS)
C
C         TESTS TO REMOVE RAIN
C
          TT(IOBS)=169+0.50*T6(IOBS)
          IF(T3(IOBS).GE.261. .AND. SCAT(IOBS).LE.6) SNOW(IOBS)=0
          IF(T3(IOBS).GE.265. .OR. T3(IOBS).GE.TT(IOBS)) SNOW(IOBS)=0
C
C         TESTS TO REMOVE COLD DESERTS
C
          PD19(IOBS)=T1(IOBS)-T2(IOBS)
          SCX(IOBS)=T4(IOBS)-T6(IOBS)
          IF(PD19(IOBS).GE.18. .AND. SC37(IOBS).LE.14. .AND.
     .        SCX(IOBS).LE.11                          ) SNOW(IOBS)=0
C
C         TESTS TO REMOVE FROZEN GROUND
C
          IF(SCAT(IOBS).LE.10 .AND. PD19(IOBS).GE.8.)    SNOW(IOBS)=0
C
        END IF
C
C       NOW CHECK TO SEE IF OVER GREENLAND AND ANTARCTICA
C       ...ASSIGN IT AS SNOW
C
        IF(RLAT(IOBS).GE. 60. .AND.
     .    (RLON(IOBS).GE.-60. .AND. RLON(IOBS).LE.-25))  SNOW(IOBS)=50.
        IF(RLAT(IOBS).GE. 72. .AND.
     .    (RLON(IOBS).GE.-72. .AND. RLON(IOBS).LE.-20))  SNOW(IOBS)=50.
        IF(RLAT(IOBS).LE.-60)                            SNOW(IOBS)=50.
      ENDDO
C
      RETURN
      END
