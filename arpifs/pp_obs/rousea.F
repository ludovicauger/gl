      SUBROUTINE ROUSEA(
     &                  KPROMA,KIDIA,KFDIA,KFLEV,
     &                  PAPHI,PUB,PVB,PSLM,
     &                  PAZO)

!**** *ROUSEA* - COMPUTATION OF THE MODIFIED ROUGHNESS LENGTHS
!                OVER SEA
!     PURPOSE
!     -------
!          COMPUTES THE ROUGHNESS LENGTH OVER SEA USING
!          AN APPROXIMATION OF THE CHARNOCK FORMULA
!          IN THE NEUTRAL CASE.

!**   INTERFACE
!     ---------
!     *CALL* ROUSEA(NMXLEN,1,MLNSET(KSET),NFLEVG,PAPHI5(1,NFLEVG),
!    I             PUF5(1,NFLEVG),PVF5(1,NFLEVG),PSLM5,
!    O             PZ05)

!        EXPLICIT ARGUMENTS
!        ------------------

!        KPROMA             - HORIZONTAL DIMENSION.                    (INPUT-C)
!        KIDIA              - INDEX OF START POINT                     (INPUT-C)
!        KFDIA              - INDEX OF END   POINT                     (INPUT-C)
!        KFLEV              - NUMBER OF INPUT PRESSURE LEVELS          (INPUT-C)
!        PAPHI(KPROMA)      - GEOPOTENTIAL MODEL LEVELS     M**2/S**2  (INPUT)
!        PUB(KPROMA)        - U-WIND COMPONENT                 M/S     (INPUT)
!        PVB(KPROMA)        - V-WIND COMPONENT                 M/S     (INPUT)
!        PSLM(KPROMA)       - SEA LAND MASK                            (INPUT)
!        PAZO(KPROMA)       - ROUGHNESS LENGTH                  M      (INPUT)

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

!        ORIGINAL   : 92-07-14
!        M. Hamrud  : 95-09-15  Some cleaning
!        L. Isaksen : 96-02-20  NFLEV --> NFLEVG
!     ------------------------------------------------------------------


      USE YOMCST   , ONLY : RG
      USE YOEVDF   , ONLY : RKAP


      REAL PAPHI(KPROMA)
      REAL PUB(KPROMA)
      REAL PVB(KPROMA)
      REAL PSLM(KPROMA)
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

!*         2.     COMPUTATION OF THE MODIFIED ROUGHNESS LENGTHS.
!                 ----------------------------------------------

      DO JL=KIDIA,KFDIA
        IF(PSLM(JL).LT.0.5) THEN
          ZWIN=SQRT(PUB(JL)**2+PVB(JL)**2)
          ZNLEV=PAPHI(JL)/RG
          IF(ZWIN.LT.3.) THEN
            ZCDN=ZA1
          ELSEIF(ZWIN.GE.3..AND.ZWIN.LE.11.7284) THEN
            ZCDN=ZA2+ZB2*ZWIN
          ELSE
            ZCDN=ZA3+ZB3*ZWIN
          ENDIF
          PAZO(JL)=ZNLEV*EXP(-RKAP/SQRT(ZCDN))
        ENDIF
      ENDDO

!     --------------------------------------------------------------

      RETURN
      END SUBROUTINE ROUSEA
