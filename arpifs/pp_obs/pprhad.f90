      SUBROUTINE PPRHAD(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV
     &                 ,KLEVB,PRPRES,LDBELO,LDBLOW,PRHMAX,PRHMIN
     &                 ,PRXP,PRXPD,PQF,PTF,PRHPP
     &                 ,PRXP5,PRXPD5,PTF5,PQF5)

!**** *PPRHAD* - POST-PROCESS RELATIVE HUMIDITY - ADJOINT.

!     PURPOSE.
!     --------
!           COMPUTES AND PERFORMS THE VERTICAL INTERPOLATION OF
!           RELATIVE HUMIDITY GIVEN MODEL CO-ORDINATE LEVEL.

!**   INTERFACE.
!     ----------
!        *CALL* *PPRHAD(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB,
!                     PRPRES,LDBELO,LDBLOW,PRXP,PRXPD,
!                     PQF,PTF,PRHPP,PRXP5,PRXPD5,PTF5,PQF5)

!        EXPLICIT ARGUMENTS
!        --------------------

!        KPROMA                    - HORIZONTAL DIMENSION.             (INPUT-C)
!        KSTART                    - START OF WORK.                    (INPUT-C)
!        KPROF                     - DEPTH OF WORK.                    (INPUT-C)
!        KFLEV                     - NUMBER OF INPUT PRESSURE LEVELS   (INPUT-C)
!        KLEVP                     - NUMBER OF OUTPUT PRESSURE LEVELS  (INPUT-C)
!        KLEVB(KPROMA,KLEVP,NPPM)  - INPUT LEVEL BELOW PRPRES          (INPUT-C)
!                                    (SEE PPFLEV)
!        PRPRES(KPROMA,KLEVP)      -  POST-PROCESSING LEVEL PRESSURES   (INPUT-C)
!        LDBELO(KPROMA,KLEVP)      - .TRUE. IF PRESSURE IS UNDER
!                                     LOWEST  MODEL LEVEL              (INPUT-C)
!        LDBLOW(KLEVP)             - FIRST LEVEL OF LDBELO CONTAINING
!                                    AT LEAST ONE .TRUE.               (INPUT-C)
!        PRHMAX               - MAXIMUM RELATIVE HUMIDITY              (INPUT-C)
!        PRHMIN               - MINIMUM RELATIVE HUMIDITY              (INPUT-C)
!        PRXP(KPROMA,0:KFLEV,NPPM) - HALF,FULL AND LN HALF,FULL LEVEL
!                                    PRESSURES (SEE PPINIT)            (INPUT)
!        PRXPD(KPROMA,0:KFLEV,NPPM) - 1./D(P) AND 1./D(LN(P))          (INPUT)
!        PQF(KPROMA,0:KFLEV)       - SPECIFIC HUMIDITY ON FULL INPUT
!                                    LEVELS.                           (INPUT)
!        PTF(KPROMA,0:KFLEV)       - TEMPERATURE ON FULL INPUT LEVELS  (INPUT)

!        PRHPP(KPROMA,KLEVP)       - POST-PROCESSED RELATIVE HUMIDITY  (OUTPUT)

!        IMPLICIT ARGUMENTS :  NONE.
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.  GPRH - COMPUTE RELATIVE HUMIDITY ON MODEL LEVELS
!     ----------  PPINTPAD - LINEAR INTERPOLATION
!                 GPRHAD - COMPUTE RELATIVE HUMIDITY ON MODEL LEVELS

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        MATS HAMRUD  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 91-01-07
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NPPM

      IMPLICIT LOGICAL (L)

      INTEGER KLEVB(KPROMA,KLEVP,NPPM)
      LOGICAL LDBELO(KPROMA,KLEVP)
      LOGICAL LDBLOW(KLEVP)
      REAL PRPRES(KPROMA,KLEVP)
      REAL PRXP(KPROMA,0:KFLEV,NPPM)
      REAL PRXPD(KPROMA,0:KFLEV,NPPM)
      REAL PQF(KPROMA,0:KFLEV)
      REAL PTF(KPROMA,0:KFLEV)
      REAL PRHPP(KPROMA,KLEVP)
      REAL PRXP5(KPROMA,0:KFLEV,NPPM)
      REAL PRXPD5(KPROMA,0:KFLEV,NPPM)
      REAL PQF5(KPROMA,0:KFLEV)
      REAL PTF5(KPROMA,0:KFLEV)

      REAL ZES(KPROMA,0:KFLEV)
      REAL ZRHF(KPROMA,0:KFLEV)
      REAL ZES5(KPROMA,0:KFLEV)
      REAL ZRHF5(KPROMA,0:KFLEV)
!     ------------------------------------------------------------------

!*       1.    POST-PROCESS RELATIVE HUMIDITY.
!              -------------------------------

      CALL GPRH(KPROMA,KSTART,KPROF,KFLEV,PRHMAX,PRHMIN
     &         ,PQF5(1,1),PTF5(1,1)
     &         ,PRXP5(1,1,2),ZES5(1,1),ZRHF5(1,1))
      DO JL=KSTART,KPROF
        ZRHF5(JL,0)=ZRHF5(JL,1)
      ENDDO

!*       1.4   CONSTANT EXTRAPOLATION BELOW LOWEST MODEL LEVEL.

      DO JLEV=0,KFLEV
        DO JL=KSTART,KPROF
          ZES(JL,JLEV)=0.0
          ZRHF(JL,JLEV)=0.0
        ENDDO
      ENDDO

      DO JLEVP=KLOLEV,KLEVP
        IF(LDBLOW(JLEVP)) THEN
          DO JL=KSTART,KPROF
            IF ( LDBELO(JL,JLEVP)) THEN
              ZRHF(JL,KFLEV)=ZRHF(JL,KFLEV)+PRHPP(JL,JLEVP)
              PRHPP(JL,JLEVP)=0.
            ENDIF
          ENDDO
        ENDIF
      ENDDO

!*       1.3   INTERPOLATE RELATIVE HUMIDITY.

      ISLCT=2
      CALL PPINTPAD(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB,
     &            ISLCT,LDBELO,LDBLOW,PRPRES,PRXP,PRXPD,
     &            ZRHF,PRHPP,PRXP5,PRXPD5,ZRHF5)

!*       1.2   PREPARE FOR EXTRAPOLATION ABOVE TOP


      DO JL=KSTART,KPROF
        ZRHF(JL,1)=ZRHF(JL,1)+ZRHF(JL,0)
      ENDDO

!*       1.1   COMPUTE RELATIVE HUMIDITY ON MODEL LEVELS.

      CALL GPRHAD(KPROMA,KSTART,KPROF,KFLEV,PRHMAX,PRHMIN
     &           ,PQF(1,1),PTF(1,1),PRXP(1,1,2),ZES(1,1)
     &           ,ZRHF(1,1),ZES5(1,1),PRXP5(1,1,2),PQF5(1,1),PTF5(1,1))

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE PPRHAD


