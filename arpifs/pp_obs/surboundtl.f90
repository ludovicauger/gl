      SUBROUTINE SURBOUNDTL(
     &                    KPROMA,KIDIA,KFDIA,KFLEV,
     &                    PQ5,PT5,PTS5,PAPH5,
     &                    PQ,PT,PTS,PAPH,PAPHI,
     &                    PWS5,PVGRAT5,PWL5,PSN5,PSLM5,
     &                    PWS,PVGRAT,PWL,PSN,
     &                    PES5,PWET5,PQS5,
     &                    PWET,PQS,
     &                    PCPTGZ,PCPTS)

!**** *SURBOUNDTL* - TANGENT LINEAR OF SURBOUND

!     PURPOSE
!     -------

!**   INTERFACE
!     ---------

!        EXPLICIT ARGUMENTS
!        ------------------

!        KPROMA            - HORIZONTAL DIMENSION.             (INPUT-C)
!        KIDIA             - INDEX OF START POINT              (INPUT-C)
!        KFDIA             - INDEX OF END   POINT              (INPUT-C)
!        KFLEV             - NUMBER OF INPUT PRESSURE LEVELS   (INPUT)
!        PAPHI(KPROMA)     - GEOPOTENTIAL LOWER MODEL LEVEL    (INPUT)
!        PQ(KPROMA)        - SPECIFIC HUMIDITY ON THE LOWER
!                            LEVEL.                            (INPUT)
!        PT(KPROMA)        - TEMPERATURE ON THE LOWER LEVEL    (INPUT)
!        PTS(KPROMA)       - TEMPERATURE AT THE SURFACE        (INPUT)
!        PAPH(KPROMA)      - HALF PRESSURE  ON THE LOWER
!                            LEVEL                            (INPUT)

!        IMPLICIT ARGUMENTS :  NONE.
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!        *GPRHTL*

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!        CARLA CARDINALI *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 92-05-22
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

      REAL PQ5(KPROMA)
      REAL PQ(KPROMA)
      REAL PT5(KPROMA)
      REAL PT(KPROMA)
      REAL PTS5(KPROMA)
      REAL PTS(KPROMA)
      REAL PAPH5(KPROMA)
      REAL PAPH(KPROMA)
      REAL PAPHI(KPROMA)
      REAL PCPTGZ(KPROMA)
      REAL PWET5(KPROMA)
      REAL PWET(KPROMA)
      REAL PQS5(KPROMA)
      REAL PQS(KPROMA)
      REAL PWS5(KPROMA)
      REAL PWS(KPROMA)
      REAL PVGRAT5(KPROMA)
      REAL PVGRAT(KPROMA)
      REAL PWL5(KPROMA)
      REAL PWL(KPROMA)
      REAL PSN5(KPROMA)
      REAL PSN(KPROMA)
      REAL PSLM5(KPROMA)
      REAL PCPTS(KPROMA)
      REAL ZRH(KPROMA)
      REAL PES5(KPROMA)
      REAL ZES(KPROMA)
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


!*         2.1    TANGENT LINEAR OF CP(Q)*T+GZ.
!                 ----------------------------

      DO JL=KIDIA,KFDIA
        PCPTGZ(JL)=RCPD*(1.+RVTMP2*PQ5(JL))*PT(JL)
     &   +PT5(JL)*RCPD*RVTMP2*PQ(JL)
     &   +PAPHI(JL)
      ENDDO

!*         2.2     COMPUTE THE TANGENT LINEAR OF THE
!                  SATURATION HUMIDITY AT THE SURFACE.

      ZRHMAX=1.0
      ZRHMIN=0.0
      CALL GPRHTL(
     &          KPROMA,KIDIA,KFDIA, 1 ,ZRHMAX,ZRHMIN,
     &          PQ,PTS,PAPH,
     &          ZES,ZRH,
     &          PES5,PAPH5,PQ5,PTS5)

      DO JL=KIDIA,KFDIA
        PQS(JL)=((PAPH5(JL)*(RETV+1.)-RETV*PES5(JL))
     &   +PES5(JL)*RETV)/(PAPH5(JL)*(RETV+1.)-RETV*PES5(JL))**2
     &   *ZES(JL)
     &   -PES5(JL)*(RETV+1.)
     &   /(PAPH5(JL)*(RETV+1.)-RETV*PES5(JL))**2*PAPH(JL)
      ENDDO

!*         2.3     TANGENT LINEAR OF CP(Q)*T AT THE SURFACE

      DO JL=KIDIA,KFDIA
        IF(PSLM5(JL).LE.0.5.OR.PQ5(JL).GT.PQS5(JL)) THEN
          PWET(JL)=0.
        ELSE
          ZVGRAT5=PVGRAT5(JL)*ZVLT
          ZWLMXI5=1./(ZWLMAX*(1.-PVGRAT5(JL)+ZVGRAT5))
          ZWS5=PWS5(JL)*ZQWSBCR
          ZWET15=0.5*(1.-COS(ZWS5))
          ZWL5=PWL5(JL)*ZWLMXI5
          ZWET25=ZWL5+(1.-ZWL5)*ZWET15
          ZSN5=PSN5(JL)*RQSNCR

          ZVGRAT=PVGRAT(JL)*ZVLT
          ZWLMXI=ZWLMAX*(PVGRAT(JL)-ZVGRAT)*ZWLMXI5**2
          ZWS=PWS(JL)*ZQWSBCR
          ZWL=PWL(JL)*ZWLMXI5+PWL5(JL)*ZWLMXI
          ZWET1=0.5*SIN(ZWS5)*ZWS
          ZWET2=ZWL*(1.-ZWET15)+(1.-ZWL5)*ZWET1
          ZSN=PSN(JL)*RQSNCR
          IF(ZSN5.GT.1.) THEN
            ZSN=0.
          ENDIF
          PWET(JL)=ZSN*(1.-ZWET25)+(1.-ZSN5)*ZWET2
        ENDIF
        PCPTS(JL)=RCPD*(1.+RVTMP2*PWET5(JL)*PQS5(JL))*PTS(JL)
     &   +PTS5(JL)*RCPD*RVTMP2*PQS5(JL)*PWET(JL)
     &   +PTS5(JL)*RCPD*RVTMP2*PWET5(JL)*PQS(JL)
      ENDDO

      IF(.NOT.LECMWF)THEN   
! prepare use of achmt Ri number
        DO JLON=KIDIA,KFDIA

          ZNEIJ(JLON)=PSLM5(JLON)*PSN5(JLON)/(PSN5(JLON)+WCRIN)
          ZDELT(JLON)=MAX(0.,SIGN(1.,RTT-PTS5(JLON)))

          ZEW= FOEW (PTS5(JLON),ZDELT(JLON))
          ZESP(JLON)=ZEW/PAPH5(JLON)
          ZQSATS(JLON)= FOQS (ZESP(JLON))

          ZHU(JLON)=1.+PSLM5(JLON)*(1.-ZNEIJ(JLON))*(0.5*(1.-COS(RPI
     &     *PWS5(JLON)/WSMX))-1.)
          ZHQ(JLON)=(1.-ZHU(JLON))*PVGRAT5(JLON)
          ZDEW=MAX(0.,SIGN(1.,PQ5(JLON)-ZQSATS(JLON)))
          ZHU(JLON)=ZHU(JLON)+ZDEW*ZHQ(JLON)
          ZHQ(JLON)=ZHQ(JLON)-ZDEW*ZHQ(JLON)

          PQS(JLON)=ZHQ(JLON)*PQ(JLON)
          PCPTS(JLON)=ZCPVMD*PQS(JLON)

        ENDDO

      ENDIF        

! ---------------------------------------------------------

      RETURN
      END SUBROUTINE SURBOUNDTL
