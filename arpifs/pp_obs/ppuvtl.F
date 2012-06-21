      SUBROUTINE PPUVTL(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB,
     &                  LDBELO,LDBLOW,PRPRESC,PRXP,PRXPD,
     &                  PUF,PVF,PUPP,PVPP,
     &                  PRXP5,PRXPD5,PUF5,PVF5)

!**** *PPUVTL* - POST-PROCESS WINDS - TANGENT LINEAR

!     PURPOSE.
!     --------
!           PERFORMS THE VERTICAL INTERPOLATION OF U AND V TO GIVEN
!       PRESSURE LEVELS

!**   INTERFACE.
!     ----------
!        *CALL* *PPUVTL(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB,
!                     LDBELO,LDBLOW,PRPRESC,PRXP,PRXPD,
!                     PUF,PVF,PUPP,PVPP)
!                     PRXP5,PRXPD5,PUF5,PVF5)

!        EXPLICIT ARGUMENTS
!        --------------------

!        KPROMA                    - HORIZONTAL DIMENSION.             (INPUT-C)
!        KSTART                    - START OF WORK.                    (INPUT-C)
!        KPROF                     - DEPTH OF WORK.                    (INPUT-C)
!        KFLEV                     - NUMBER OF INPUT PRESSURE LEVELS   (INPUT-C)
!        KLEVP                     - NUMBER OF OUTPUT PRESSURE LEVELS  (INPUT-C)
!        KLEVB(KPROMA,KLEVP,NPPM)  - INPUT LEVEL BELOW PRPRESC         (INPUT-C)
!                                    (SEE PPFLEV)
!        PRPRESC(KPROMA,KLEVP)     - LOG(POST-PROCESSING LEVEL PRESS.) (INPUT-C)
!        LDBELO(KPROMA,KLEVP)      - .TRUE. IF PRESSURE IS UNDER
!                                     LOWEST  MODEL LEVEL              (INPUT-C)
!        LDBLOW(KLEVP)             - FIRST LEVEL OF LDBELO CONTAINING
!                                    AT LEAST ONE .TRUE.               (INPUT-C)
!        PRXP(KPROMA,0:KFLEV,NPPM) - HALF,FULL AND LN HALF,FULL LEVEL
!                                    PRESSURES (SEE PPINIT)            (INPUT)
!        PRXPD(KPROMA,0:KFLEV,NPPM)- 1./D(P) AND 1./D(LN(P))           (INPUT)
!        PUF(KPROMA,0:KFLEV)       - ZONAL WIND ON FULL INPUT LEVELS   (INPUT)
!        PVF(KPROMA,0:KFLEV)       - MERID. WIND ON FULL INPUT LEVELS  (INPUT)

!        PUPP(KPROMA,KLEVP)        - POST-PROCESSED ZONAL WIND         (OUTPUT)
!        PVPP(KPROMA,KLEVP)        - POST-PROCESSED MERIDIONAL WIND    (OUTPUT)

!        IMPLICIT ARGUMENTS :  NONE.
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.  PPINTPTL - LINEAR INTERPOLATION
!     ----------  PPITPQTL - QUADRATIC INTERPOLATION FOR TOP LEVELS

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        MATS HAMRUD AND PHILIPPE COURTIER  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 89-01-26
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NPPM
      USE YOMCT0   , ONLY : LOLDPP

      IMPLICIT LOGICAL (L)

      INTEGER KLEVB(KPROMA,KLEVP,NPPM)
      LOGICAL LDBELO(KPROMA,KLEVP)
      LOGICAL LDBLOW(KLEVP)
      REAL PRPRESC(KPROMA,KLEVP)
      REAL PRXP(KPROMA,0:KFLEV,NPPM)
      REAL PRXPD(KPROMA,0:KFLEV,NPPM)
      REAL PUF(KPROMA,0:KFLEV)
      REAL PVF(KPROMA,0:KFLEV)
      REAL PUPP(KPROMA,KLEVP)
      REAL PVPP(KPROMA,KLEVP)
      REAL PRXP5(KPROMA,0:KFLEV,NPPM), PRXPD5(KPROMA,0:KFLEV,NPPM)
      REAL PUF5(KPROMA,0:KFLEV),       PVF5(KPROMA,0:KFLEV)
!     ------------------------------------------------------------------
      IF(LOLDPP) THEN
        CALL PPUVTL_OLD(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB,
     &   LDBELO,LDBLOW,PRPRESC,PRXP,PRXPD,
     &   PUF,PVF,PUPP,PVPP,
     &   PRXP5,PRXPD5,PUF5,PVF5)
        RETURN
      ENDIF

!*       1.    POST-PROCESS WINDS.
!              -------------------

      ISLCT=4

!*       1.1   PREPARE FOR EXTRAPOLATION ABOVE TOP MODEL LEVEL.


      DO JL=KSTART,KPROF
        PUF5(JL,0)=PUF5(JL,2)+PRXP5(JL,2,ISLCT)*PRXPD5(JL,1,ISLCT)*
     &   (PUF5(JL,1)-PUF5(JL,2))
        PVF5(JL,0)=PVF5(JL,2)+PRXP5(JL,2,ISLCT)*PRXPD5(JL,1,ISLCT)*
     &   (PVF5(JL,1)-PVF5(JL,2))

        PUF(JL,0)=PUF(JL,2)+
     &   PRXP(JL,2,ISLCT)*PRXPD5(JL,1,ISLCT)*(PUF5(JL,1)-PUF5(JL,2))+
     &   PRXP5(JL,2,ISLCT)*PRXPD(JL,1,ISLCT)*(PUF5(JL,1)-PUF5(JL,2))+
     &   PRXP5(JL,2,ISLCT)*PRXPD5(JL,1,ISLCT)*(PUF(JL,1)-PUF(JL,2))
        PVF(JL,0)=PVF(JL,2)+
     &   PRXP(JL,2,ISLCT)*PRXPD5(JL,1,ISLCT)*(PVF5(JL,1)-PVF5(JL,2))+
     &   PRXP5(JL,2,ISLCT)*PRXPD(JL,1,ISLCT)*(PVF5(JL,1)-PVF5(JL,2))+
     &   PRXP5(JL,2,ISLCT)*PRXPD5(JL,1,ISLCT)*(PVF(JL,1)-PVF(JL,2))
      ENDDO


!*       1.2   INTERPOLATE WINDS.
      CALL PPINTPTL(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB,
     &              ISLCT,LDBELO,LDBLOW,PRPRESC,PRXP,PRXPD,PUF,PUPP,
     &              PRXP5,PRXPD5,PUF5)
      CALL PPINTPTL(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB,
     &              ISLCT,LDBELO,LDBLOW,PRPRESC,PRXP,PRXPD,PVF,PVPP,
     &              PRXP5,PRXPD5,PVF5)

!*       1.3   CONSTANT EXTRAPOLATION BELOW LOWEST MODEL LEVEL.

      DO JLEVP=KLOLEV,KLEVP
        IF(LDBLOW(JLEVP)) THEN
          DO JL=KSTART,KPROF
            IF ( LDBELO(JL,JLEVP)) THEN
              PUPP(JL,JLEVP)=PUF(JL,KFLEV)
              PVPP(JL,JLEVP)=PVF(JL,KFLEV)
            ENDIF
          ENDDO
        ENDIF
      ENDDO

!*       1.4   MODIFY INTERPOLATION/EXTRAPOLATION ABOVE SECOND
!*          FULL MODEL LEVEL. FIT QUADRATIC POLYNOMIAL IN LN(P).

!     CALL PPITPQTL(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,ISLCT,
!    1              PRPRESC,PRXP,PUF,
!    2              PRXP5,PUF5,
!    3              PUPP)
!     CALL PPITPQTL(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,ISLCT,
!    1              PRPRESC,PRXP,PVF,
!    2              PRXP5,PVF5,
!    3              PVPP)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE PPUVTL
