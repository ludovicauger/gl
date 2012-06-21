      SUBROUTINE PPT2M(
     &                 KPROMA,KIDIA,KFDIA,KFLEV,
     &                 PQ,PAPHI,
     &                 PCPTGZ,PCPTS,
     &                 PRI,PBN,PBH,
     &                 PT2M)

!**** *PPT2M* - POST-PROCESSED 2 METRES TEMPERATURE

!     PURPOSE
!     -------
!          COMPUTE FROM THE MODEL VALUES AT THE OBSERVATION
!          POINT THE TEMPERATURE AT 2 METRES

!**   INTERFACE
!     ---------
!       *CALL* *PPT2M(
!     C               KPROMA,KIDIA,KFDIA,NFLEVG,
!     I               ZQF5(1,NFLEVG),ZAPHI(1,NFLEVG),
!     I               PCPTGZ,PCPTS,
!     I               ZRI,ZBN,ZBH,
!     O               PT2M)

!        EXPLICIT ARGUMENTS
!        ------------------

!        KPROMA            - HORIZONTAL DIMENSION.                   (INPUT-C)
!        KIDIA             - INDEX OF START POINT                    (INPUT-C)
!        KFDIA             - INDEX OF END   POINT                    (INPUT-C)
!        KFLEV             - NUMBER OF INPUT PRESSURE LEVELS         (INPUT-C)
!        PQ(KPROMA)        - SPECIFIC HUMIDITY               Kg/Kg   (INPUT)
!        PAPHI(KPROMA)     - GEOPOTENTIAL MODEL LEVELS     M**2/S**2 (INPUT)
!        PCPTGZ(KPROMA)    - STATIC ENERGY LOWER LEVEL     M**2/S**2 (INPUT)
!        PCPTS(KPROMA)     - STATIC ENERGY AT THE SURFACE  M**2/S**2 (INPUT)
!        PRI(KPROMA)       - RICHARSON NUMBER                        (OUTPUT)
!        PBN(KPROMA)       - NEUTRAL COEFFICIENT                     (OUTPUT)
!        PBH(KPROMA)       - HEAT COEFFICIENT                        (OUTPUT)
!        PT2M(KPROMA)      - POST-PROCESSED TEMPERATUE               (OUTPUT)   TPUT)

!        IMPLICIT ARGUMENTS :  NONE.
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!        NONE

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!        CARLA CARDINALI *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL   : 92-05-22
!        L. Isaksen : 96-02-20  NFLEV --> NFLEVG
!        E. Andersson 97-04-10  Change back from 15m to 2m.
!     ------------------------------------------------------------------


      USE YOMCST   , ONLY : RG       ,RCPD
      USE YOETHF   , ONLY : RVTMP2


      REAL PQ(KPROMA)
      REAL PAPHI(KPROMA)
      REAL PCPTGZ(KPROMA)
      REAL PCPTS(KPROMA)
      REAL PRI(KPROMA)
      REAL PBN(KPROMA)
      REAL PBH(KPROMA)
      REAL PT2M(KPROMA)

!     1.     DEFINITION OF THE CONSTANTS
!            ---------------------------
      ZHTQ=2.*RG

!     2.    POST-PROCESSED TEMPERATURE

      DO JL=KIDIA,KFDIA
        ZRAT=ZHTQ/PAPHI(JL)
        ZCBN=LOG(1.+(EXP(PBN(JL))-1.)*ZRAT)
        ZCBS=-(PBN(JL)-PBH(JL))*ZRAT
        ZCBU=-LOG(1.+(EXP(PBN(JL)-PBH(JL))-1.)*ZRAT)
        IF(PRI(JL).GE.0.) THEN
          ZRED=(ZCBN+ZCBS)/PBH(JL)
        ELSE
          ZRED=(ZCBN+ZCBU)/PBH(JL)
        ENDIF
        ZH2M=PCPTS(JL)+ZRED*(PCPTGZ(JL)-PCPTS(JL))
        PT2M(JL)=(ZH2M-ZHTQ)/(RCPD*(1.+RVTMP2*PQ(JL)))
      ENDDO

!     ----------------------------------------------------------

      RETURN
      END SUBROUTINE PPT2M
