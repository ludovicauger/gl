      SUBROUTINE SURBOUNDAD(
     &                    KPROMA,KIDIA,KFDIA,KFLEV,
     &                    PQ5,PT5,PTS5,PAPH5,
     &                    PQ,PT,PTS,PAPH,PAPHI,
     &                    PWS5,PVGRAT5,PWL5,PSN5,PSLM5,
     &                    PWS,PVGRAT,PWL,PSN,
     &                    PES5,PWET5,PQS5,
     &                    PWET,PQS,
     &                    PCPTGZ,PCPTS)

!**** *SURBOUNDAD* - ADJOINT OF TANGENT LINEAR OF SURBOUND

!     PURPOSE
!     -------

!**   INTERFACE
!     ---------

!        EXPLICIT ARGUMENTS
!        ------------------

!        KPROMA            - HORIZONTAL DIMENSION.             (INPUT-C)
!        KIDIA             - INDEX OF START POINT              (INPUT-C)
!        KFDIA             - INDEX OF END   POINT              (INPUT-C)
!        KFLEV             - NUMBER OF INPUT PRESSURE LEVELS   (INPUT-C)
!        PAPHI(KPROMA)     - GEOPOTENTIAL LOWER MODEL LEVEL    (INPUT)
!        PQ(KPROMA)        - SPECIFIC HUMIDITY ON THE LOWER
!                            LEVEL.                            (INPUT)
!        PT(KPROMA)        - TEMPERATURE ON THE LOWER LEVEL    (INPUT)
!        PTS(KPROMA)       - TEMPERATURE AT THE SURFACE        (INPUT)
!        PAPH(KPROMA)      - HALF PRESSURE  ON THE LOWER
!                            LEVEL                             (INPUT)

!        IMPLICIT ARGUMENTS :  NONE.
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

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



      USE YOMCST   , ONLY : RPI      ,RV       ,RCPD     ,RCPV     ,
     &            RETV     ,RCW      ,RCS      ,RLVTT    ,RLSTT    ,
     &            RTT      ,RALPW    ,RBETW    ,RGAMW    ,RALPS    ,
     &            RBETS    ,RGAMS    ,RALPD    ,RBETD    ,RGAMD
      USE YOMCT0B  , ONLY : LECMWF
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

!     1.2   INITIALIZATION

      DO JL=KIDIA,KFDIA
        ZES(JL)=0.
        ZRH(JL)=0.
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

          PQS(JLON)=PQS(JLON)+ZCPVMD*PCPTS(JLON)
          PCPTS(JLON)=0.
          PQ(JLON)=PQ(JLON)+ZHQ(JLON)*PQS(JLON)
          PQS(JLON)=0.

        ENDDO

      ENDIF        

!*         2.1  ADJOINT OF TANGENT LINEAR OF CP(Q)*T

      DO JL=KIDIA,KFDIA
        ZSN=0.
        ZWET2=0.
        ZWL=0.
        ZWET1=0.
        ZWS=0.
        ZWLMXI=0.
        ZVGRAT=0.
        PTS(JL)=PTS(JL)+RCPD*(1.+RVTMP2*PWET5(JL)*PQS5(JL))*PCPTS(JL)
        PWET(JL)=PWET(JL)+PTS5(JL)*RCPD*RVTMP2*PQS5(JL)*PCPTS(JL)
        PQS(JL)=PQS(JL)+PTS5(JL)*RCPD*RVTMP2*PWET5(JL)*PCPTS(JL)
        PCPTS(JL)=0.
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
          ZSN=ZSN+PWET(JL)*(1.-ZWET25)
          ZWET2=ZWET2+(1.-ZSN5)*PWET(JL)
          IF(ZSN5.GT.1.) THEN
            ZSN=0.
          ENDIF
          PSN(JL)=PSN(JL)+ZSN*RQSNCR
          ZWL=ZWL+ZWET2*(1.-ZWET15)
          ZWET1=ZWET1+(1.-ZWL5)*ZWET2
          ZWS=ZWS+0.5*SIN(ZWS5)*ZWET1
          PWL(JL)=PWL(JL)+ZWL*ZWLMXI5
          ZWLMXI=ZWLMXI+PWL5(JL)*ZWL
          PWS(JL)=PWS(JL)+ZWS*ZQWSBCR
          PVGRAT(JL)=PVGRAT(JL)+ZWLMXI*ZWLMAX*ZWLMXI5**2
          ZVGRAT=ZVGRAT-ZWLMXI*ZWLMAX*ZWLMXI5**2
          PVGRAT(JL)=PVGRAT(JL)+ZVGRAT*ZVLT
          PWET(JL)=0.
        ENDIF
      ENDDO

!*         2.2     COMPUTE THE ADJOINT OF TANGENT LINEAR OF THE
!                  SATURATION HUMIDITY AT THE SURFACE.

      DO JL=KIDIA,KFDIA
        ZES(JL)=ZES(JL)+((PAPH5(JL)*(RETV+1.)-RETV*PES5(JL))
     &   +PES5(JL)*RETV)/(PAPH5(JL)*(RETV+1.)-RETV*PES5(JL))**2
     &   *PQS(JL)
        PAPH(JL)=PAPH(JL)-PES5(JL)*(RETV+1.)
     &   /(PAPH5(JL)*(RETV+1.)-RETV*PES5(JL))**2*PQS(JL)
        PQS(JL)=0.
      ENDDO
      ZRHMAX=1.0
      ZRHMIN=0.0
      CALL GPRHAD(
     &          KPROMA,KIDIA,KFDIA, 1 ,ZRHMAX,ZRHMIN,
     &          PQ,PTS,PAPH,
     &          ZES,ZRH,
     &          PES5,PAPH5,PQ5,PTS5)


!*         2.3   ADJOINT OF TANGENT LINEAR OF CP(Q)*T+GZ.
!                ----------------------------------------
      DO JL=KIDIA,KFDIA
        PT(JL)=PT(JL)+RCPD*(1.+RVTMP2*PQ5(JL))*PCPTGZ(JL)
        PQ(JL)=PQ(JL)+PT5(JL)*RCPD*RVTMP2*PCPTGZ(JL)
        PAPHI(JL)=PAPHI(JL)+PCPTGZ(JL)
        PCPTGZ(JL)=0.
      ENDDO

! ---------------------------------------------------------

      RETURN
      END SUBROUTINE SURBOUNDAD
