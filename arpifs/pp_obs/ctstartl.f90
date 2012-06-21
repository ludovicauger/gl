      SUBROUTINE CTSTARTL(KPROMA,KSTART,KPROF,PTB,PRESBH,PRESBF,POROG
     &                   ,PTSTAR,PT0,PTB5,PRESBH5,PRESBF5)

!**** *CTSTARTL* - COMPUTES STANDARD SURFACE TEMPERATURE - TANGENT LINEAR
!                              AND SURFACE TEMPERATURE.

!     PURPOSE.
!     --------
!           COMPUTES THE STANDARD SURFACE TEMPERATURE AND THE SURFACE
!           TEMPERATURE TO BE USED FOR EXTRAPOLATIONS OF TEMPERATURE
!           AND GEOPOTENTIEL.

!**   INTERFACE.
!     ----------
!        *CALL* *CTSTARTL(KPROMA,KSTART,KPROF,PTB,PRESBH,PRESBF,POROG
!                        ,PTSTAR,PT0,PTB5,PRESBH5,PRESBF5)

!        EXPLICIT ARGUMENTS
!        --------------------

!        KPROMA         - HORIZONTAL DIMENSIONS.             (INPUT-C)
!        KSTART         - START OF WORK                      (INPUT-C)
!        KPROF          - DEPTH OF WORK                      (INPUT-C)
!        POROG(KPROMA)  - MODEL ORGRAPHY                     (INPUT-C)
!        PTB(KPROMA)    - TEMPERATURE AT LOWEST MODEL LEVEL  (INPUT)
!        PRESBH(KPROMA) - LOWEST MODEL HALF LEVEL PRESSURES  (INPUT)
!        PRESBF(KPROMA) - LOWEST MODEL FULL LEVEL PRESSURES  (INPUT)

!        PTSTAR(KPROMA) - SURFACE TEMPERATURE                (OUTPUT)
!        PT0(KPROMA)    - STANDARD SURFACE TEMPERATURE       (OUTPUT)
!        PTB5(KPROMA)    - TEMPERATURE AT LOWEST MODEL LEVEL  (INPUT-T)
!        PRESBH5(KPROMA) - LOWEST MODEL HALF LEVEL PRESSURES  (INPUT-T)
!        PRESBF5(KPROMA) - LOWEST MODEL FULL LEVEL PRESSURES  (INPUT-T)

!        IMPLICIT ARGUMENTS :    CONSTANTS FROM YOMSTA,YOMCST.
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.   NONE.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        MATS HAMRUD *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 91-01-17
!     ------------------------------------------------------------------

      USE YOMCST   , ONLY : RG       ,RD
      USE YOMSTA   , ONLY : RDTDZ1

      IMPLICIT LOGICAL (L)
      REAL PTB(KPROMA)
      REAL PRESBH(KPROMA)
      REAL PRESBF(KPROMA)
      REAL POROG(KPROMA)
      REAL PTSTAR(KPROMA)
      REAL PT0(KPROMA)
      REAL PTB5(KPROMA)
      REAL PRESBH5(KPROMA)
      REAL PRESBF5(KPROMA)

!     ------------------------------------------------------------------

!*       1.    COMPUTES SURFACE TEMPERATURE
!*             THEN STANDARD SURFACE TEMPERATURE.


      ZDTDZSG=-RDTDZ1/RG
      ZALPHA=ZDTDZSG*RD
      DO JL=KSTART,KPROF
        PTSTAR(JL)=PTB(JL)*(1.0+ZALPHA*(PRESBH5(JL)/PRESBF5(JL)-1.0))
     &   +PTB5(JL)*ZALPHA*(1.0/PRESBF5(JL)*PRESBH(JL)
     &   -PRESBH5(JL)/PRESBF5(JL)**2*PRESBF(JL))
        PT0(JL)=PTSTAR(JL)
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CTSTARTL

