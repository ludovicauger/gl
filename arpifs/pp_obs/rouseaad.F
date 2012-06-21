      SUBROUTINE ROUSEAAD(
     &                  KPROMA,KIDIA,KFDIA,KFLEV,
     &                  PAPHI5,PUB5,PVB5,PSLM5,
     &                  PAPHI,PUB,PVB,
     &                  PAZO)

!**** *ROUSEATL* - ADJOINT OF ROUSEATL

!     PURPOSE
!     -------
!          ADJOINT OF THE TANGENT LINEAR OF ROUSEA


!        EXPLICIT ARGUMENTS
!        ------------------

!        KPROMA             - HORIZONTAL DIMENSION.                    (INPUT-C)
!        KIDIA              - INDEX OF START POINT                     (INPUT-C)
!        KFDIA              - INDEX OF END   POINT                     (INPUT-C)
!        KFLEV              - NUMBER OF INPUT PRESSURE LEVELS          (INPUT-C)
!        PAPHI5(KPROMA)     - GEOPOTENTIAL MODEL LEVELS     M**2/S**2  (INPUT)
!        PUB5(KPROMA)       - U-WIND COMPONENT                 M/S     (INPUT)
!        PVB5(KPROMA)       - V-WIND COMPONENT                 M/S     (INPUT)
!        PSLM5(KPROMA)      - SEA LAND MASK                            (INPUT)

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

!        ORIGINAL : 92-07-14
!        M.Hamrud : 95-09-15  Some cleaning
!     ------------------------------------------------------------------


      USE YOMCST   , ONLY : RG
      USE YOEVDF   , ONLY : RKAP


      REAL PAPHI5(KPROMA)
      REAL PAPHI(KPROMA)
      REAL PUB5(KPROMA)
      REAL PUB(KPROMA)
      REAL PVB5(KPROMA)
      REAL PVB(KPROMA)
      REAL PSLM5(KPROMA)
      REAL PAZO(KPROMA)


!     1.     DEFINITION OF THE CONSTANTS
!            ---------------------------

!*    1.1    PHISICAL CONSTANTS

!*    1.2  *RKAP* IS THE VON KARMAN CONSTANT

!*    1.3     COMPUTATIONAL CONSTANTS.

      ZA1=0.756/1000.
      ZA2=0.60/1000.
      ZA3=0.79/1000.
      ZB2=0.052/1000.
      ZB3=0.0358/1000.

!*         2.     COMPUTATION OF THE ADJOINT

!*         2.1    INITIALIZE LOCAL VARIABLES


      DO JL=KIDIA,KFDIA
        IF(PSLM5(JL).LT.0.5) THEN
          ZWIN5=SQRT(PUB5(JL)**2+PVB5(JL)**2)
          ZNLEV5=PAPHI5(JL)/RG
          IF(ZWIN5.LT.3.) THEN
            ZCDN5=ZA1
          ELSEIF(ZWIN5.GE.3..AND.ZWIN5.LE.11.7284) THEN
            ZCDN5=ZA2+ZB2*ZWIN5
          ELSE
            ZCDN5=ZA3+ZB3*ZWIN5
          ENDIF
        ENDIF

        IF(PSLM5(JL).LT.0.5) THEN
          ZNLEV=0.
          ZCDN=0.
          ZWIN=0.
          ZNLEV=ZNLEV+EXP(-RKAP/SQRT(ZCDN5))*PAZO(JL)
          ZCDN=ZCDN+ZNLEV5*EXP(-RKAP/SQRT(ZCDN5))
     &          *RKAP/(ZCDN5*2.*SQRT(ZCDN5))*PAZO(JL)
          IF(ZWIN5.LT.3.) THEN
            ZWIN=ZWIN
          ELSEIF(ZWIN5.GE.3..AND.ZWIN5.LE.11.7284) THEN
            ZWIN=ZWIN+ZB2*ZCDN
          ELSE
            ZWIN=ZWIN+ZB3*ZCDN
          ENDIF
          PAPHI(JL)=PAPHI(JL)+ZNLEV/RG
          PUB(JL)=PUB(JL)+1./ZWIN5*PUB5(JL)*ZWIN
          PVB(JL)=PVB(JL)+1./ZWIN5*PVB5(JL)*ZWIN
        ENDIF
      ENDDO

!     --------------------------------------------------------------

      RETURN
      END SUBROUTINE ROUSEAAD
