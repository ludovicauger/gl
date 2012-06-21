      SUBROUTINE SURBOUND(
     &                    KPROMA,KIDIA,KFDIA,KFLEV,
     &                    PAPHI,PQ,PT,PTS,PAPH,
     &                    PWS,PVGRAT,PWL,PSN,PSLM,
     &                    PES,PCPTGZ,PWET,PQS,PCPTS)

!**** *SURBOUND* - NEW THERMODYNAMIC VARIABLE AND BOUNDARY CONDITION

!     PURPOSE
!     -------
!          COMPUTE THE NEW THERMODYNAMIC VARIABLE ,THE STATIC
!          ENERGY, TO USE INSTEAD OF THE TEMPERATURE VARIABLE
!          AND COMPUTE THE BOUNDARY CONDITIONS

!**   INTERFACE
!     ---------
!    *CALL* *SURBOUND(
!    C                 KPROMA,KIDIA,KFDIA,NFLEVG,
!    I                 ZAPHI5(1,NFLEVG),ZQF5(1,NFLEVG),ZTF5(1,NFLEVG),
!    I                 ZT05,ZPRESH5(1,NFLEVG),
!    I                 ZWS5,ZVGRAT5,ZWL5,
!    I                 ZSN5,ZSLM5,
!    O                 ZCPTGZ5,ZWET5,ZQS5(1,NFLEVG+1),ZCPTS5)

!        EXPLICIT ARGUMENTS
!        ------------------

!        KPROMA            - HORIZONTAL DIMENSION.                  (INPUT-C)
!        KIDIA             - INDEX OF START POINT                   (INPUT-C)
!        KFDIA             - INDEX OF END   POINT                   (INPUT-C)
!        KFLEV             - NUMBER OF INPUT PRESSURE LEVELS        (INPUT-C)
!        PAPHI (KPROMA)    - GEOPOTENTIAL MODEL LEVELS    M**2/S**2 (INPUT)
!        PQ (KPROMA)       - SPECIFIC HUMIDITY ON THE LOWER
!                            LEVEL.                         Kg/Kg   (INPUT)
!        PT (KPROMA)       - TEMPERATURE ON THE LOWER LEVEL   K     (INPUT)
!        PTS (KPROMA)      - TEMPERATURE AT THE SURFACE       K     (INPUT)
!        PAPH (KPROMA)     - HALF PRESSURE  ON THE LOWER
!                            LEVEL                            Pa    (INPUT)
!        PWS (KPROMA)      - SOIL MOISTURE                    M     (INPUT)
!        PVGRAT (KPROMA)   - VEGETATION RATIO                       (INPUT)
!        PWL (KPROMA)      - SKIN RESERVOIR WATER CONTENT     M     (INPUT)
!        PSN (KPROMA)      - SNOW (EQUIVALENT WATER DEPTH)    M     (INPUT)
!        PSLM (KPROMA)     - SEA/LAND MASK                          (INPUT)
!        PCPTGZ (KPROMA)   - STATIC ENERGY (LOWER LEVEL)  M**2/S**2 (OUTPUT)
!        PQS (KPROMA)      - SATURATION HUMIDITY            Kg/Kg   (OUTPUT)
!        PWET (KPROMA)     - WETNESS                          M     (OUTPUT)
!        PCPTS (KPROMA)    - STATIC ENERGY AT THE SURFACE M**2/S**2 (OUTPUT)

!        IMPLICIT ARGUMENTS :  NONE.
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!        *GPRH*

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!        CARLA CARDINALI *ECMWF*

!        ORIGINAL   : 92-05-22
!        L. Isaksen : 96-02-20  NFLEV --> NFLEVG
!        MODIFICATION : P. MOLL 18 juillet 1996  ACHMT transplantation
!     ------------------------------------------------------------------



      USE YOMCT0B  , ONLY : LECMWF
      USE YOMCST   , ONLY : RPI      ,RV       ,RCPD     ,RCPV     ,
     &            RETV     ,RCW      ,RCS      ,RLVTT    ,RLSTT    ,
     &            RTT      ,RALPW    ,RBETW    ,RGAMW    ,RALPS    ,
     &            RBETS    ,RGAMS    ,RALPD    ,RBETD    ,RGAMD
      USE YOETHF   , ONLY : RVTMP2
      USE YOESOIL  , ONLY : RQSNCR
      USE YOMPHY1  , ONLY : WCRIN    ,WSMX

      IMPLICIT LOGICAL(L)
!C

      REAL PAPHI(KPROMA)
      REAL PQ(KPROMA)
      REAL PT(KPROMA)
      REAL PTS(KPROMA)
      REAL PAPH(KPROMA)
      REAL PWS(KPROMA)
      REAL PVGRAT(KPROMA)
      REAL PWL(KPROMA)
      REAL PSN(KPROMA)
      REAL PSLM(KPROMA)
      REAL PCPTGZ(KPROMA)
      REAL PWET(KPROMA)
      REAL PQS(KPROMA)
      REAL PCPTS(KPROMA)
      REAL ZRH(KPROMA)
      REAL PES(KPROMA)
      REAL ZHU(KPROMA),ZQSATS(KPROMA),ZHQ(KPROMA),ZESP(KPROMA)
      REAL ZDELT(KPROMA),ZNEIJ(KPROMA)

#include "fcttrm.h"

!     1.     DEFINITION OF THE CONSTANTS
!            ---------------------------


!*    1.1    PHISICAL CONSTANTS

      RVTMP2=RCPV/RCPD-1.
      RQSNCR=1.0/0.015
      ZWSMAX=.02
      ZQWSBCR=RPI/ZWSMAX
      ZWLMAX=2.E-4
      ZVLT=4.
      ZCPVMD=RCPV-RCPD

!*         2.     NEW THERMODYNAMIC VARIABLE AND BOUNDARY CONDITIONS.
!                 ---------------------------------------------------


!*         2.1     REPLACE T BY CP(Q)*T+GZ IN THE ATMOSPHERE.

      DO JL=KIDIA,KFDIA
        PCPTGZ(JL)=PAPHI(JL)+PT(JL)*RCPD*(1.+RVTMP2*PQ(JL))
      ENDDO

!*         2.2     COMPUTE THE SATURATION HUMIDITY AT THE SURFACE.

      ZRHMAX=1.0
      ZRHMIN=0.0
      CALL GPRH(
     &          KPROMA,KIDIA,KFDIA, 1 ,ZRHMAX,ZRHMIN,
     &          PQ,PTS,PAPH,
     &          PES,ZRH )
      DO JL=KIDIA,KFDIA
        PQS(JL)=PES(JL)/(PAPH(JL)*(RETV+1.)-RETV*PES(JL))
      ENDDO

!*         2.3     SOIL MOISTURE PARAMETERS AND CP(Q)*T AT SURFACE.

      DO JL=KIDIA,KFDIA
        IF(PSLM(JL).LE.0.5.OR.PQ(JL).GT.PQS(JL)) THEN
          PWET(JL)=1.
        ELSE
          ZVGRAT=PVGRAT(JL)*ZVLT
          ZWLMXI=1./(ZWLMAX*(1.-PVGRAT(JL)+ZVGRAT))
          ZWS=PWS(JL)*ZQWSBCR
          ZWL=PWL(JL)*ZWLMXI
          ZSN=PSN(JL)*RQSNCR
          ZWET1=0.5*(1.-COS(ZWS))
          ZWET2=ZWL+(1.-ZWL)*ZWET1
          IF(ZSN.GT.1.)THEN
            ZSN=1.
          ENDIF
          PWET(JL)=ZSN+(1.-ZSN)*ZWET2
        ENDIF
        PCPTS(JL)=PTS(JL)*RCPD*(1.+RVTMP2*PWET(JL)*PQS(JL))
      ENDDO

      IF(.NOT.LECMWF)THEN   
! prepare use of achmt Ri number
        DO JLON=KIDIA,KFDIA

          ZNEIJ(JLON)=PSLM(JLON)*PSN(JLON)/(PSN(JLON)+WCRIN)
          ZDELT(JLON)=MAX(0.,SIGN(1.,RTT-PTS(JLON)))

          ZEW= FOEW (PTS(JLON),ZDELT(JLON))
          ZESP(JLON)=ZEW/PAPH(JLON)
          ZQSATS(JLON)= FOQS (ZESP(JLON))

          ZHU(JLON)=1.+PSLM(JLON)*(1.-ZNEIJ(JLON))*(0.5*(1.-COS(RPI
     &     *PWS(JLON)/WSMX))-1.)
          ZHQ(JLON)=(1.-ZHU(JLON))*PVGRAT(JLON)
          ZDEW=MAX(0.,SIGN(1.,PQ(JLON)-ZQSATS(JLON)))
          ZHU(JLON)=ZHU(JLON)+ZDEW*ZHQ(JLON)
          ZHQ(JLON)=ZHQ(JLON)-ZDEW*ZHQ(JLON)

          PQS(JLON)=ZHU(JLON)*ZQSATS(JLON)+ZHQ(JLON)*PQ(JLON)
          PCPTS(JLON)=RCPD+ZCPVMD*PQS(JLON)

        ENDDO

      ENDIF        


! ---------------------------------------------------------

      RETURN
      END SUBROUTINE SURBOUND
