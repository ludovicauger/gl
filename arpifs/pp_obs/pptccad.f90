      SUBROUTINE PPTCCAD(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB,
     &                   PRPRES,LDBELO,LDBELS,LDBLOW,LDBLES,
     &                   PRXP,PRXPD,PCCF,
     &                   PTCCPP,
     &                   PXP5,PXPD5,PCCF5)

!**** *PPTCCAD* - POST-PROCESS TOTAL CLOUD COVER

!     PURPOSE.
!     --------

!        PERFORMS THE VERTICAL INTEGRATION OF CLOUD COVER

!**   INTERFACE.
!     ----------
!        *CALL* *PPTCCAD(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB,
!                        PRPRES,LDBELO,LDBELS,LDBLOW,LDBLES,
!                        PRXP,PRXPD,PCCF,
!                        PTCCPP,
!                        PXP5,PXPD5,PCCF5)

!        EXPLICIT ARGUMENTS
!        ------------------

!        KPROMA                    - HORIZONTAL DIMENSION.             (INPUT-C)
!        KSTART                    - START OF WORK.                    (INPUT-C)
!        KPROF                     - DEPTH OF WORK.                    (INPUT-C)
!        KFLEV                     - NUMBER OF INPUT PRESSURE LEVELS   (INPUT-C)
!        KLEVP                     - NUMBER OF OUTPUT PRESSURE LEVELS  (INPUT-C)
!        KLOLEV                    - BEGINING FOR THE INTERPOLATION    (INPUT-C)
!        KLEVB(KPROMA,KLEVP,NPPM)  - INPUT LEVEL BELOW PRPRES          (INPUT-C)
!                                    (SEE PPFLEV)
!        PRPRES(KPROMA,KFLEV)       - POST-PROCESS   LEVEL PRESSURES.   (INPUT-C)
!        LDBELO(KPROMA,KLEVP)      - .TRUE. IF PRESSURE IS UNDER
!                                     LOWEST (FULL) MODEL LEVEL        (INPUT-C)
!        LDBELS(KPROMA,KLEVP)      - .TRUE. IF PRESSURE IS UNDER
!                                     MODEL SURFACE                    (INPUT-C)
!        LDBLOW                    - .TRUE. IF LDBELO(J) IS CONTAINING
!                                    AT LEAST ONE .TRUE.               (INPUT-C)
!        LDBLES                    - .TRUE. IF LDBELS(J) IS CONTAINING
!                                    AT LEAST ONE .TRUE.               (INPUT-C)
!        PRXP(KPROMA,0:KFLEV,NPPM) - HALF,FULL AND LN HALF,FULL LEVEL
!                                    PRESSURES (SEE PPINIT)            (INPUT)
!        PRXPD(KPROMA,0:KFLEV,NPPM)- 1./D(P) AND 1./D(LN(P))           (INPUT)
!        PCCF(KPROMA,0:KFLEV)      - CLOUD COVER ON FULL INPUT LEVELS  (INPUT)

!        PTCCPP(KPROMA,KLEVP)      - POST-PROCESSED CLOUD COVER       (OUTPUT)
!                                    PRESSURES (SEE PPINIT)            (INPUT)
!        PCCF5(KPROMA,0:KFLEV)      - CLOUD COVER ON FULL INPUT LEVELS  (INPUT)

!        IMPLICIT ARGUMENTS :  CONSTANTS FROM YOMCST AND YOMSTA.
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.  PPINTP - LINEAR INTERPOLATION
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        D. VASILJEVIC  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 93-01-12
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NPPM
      USE YOMCST   , ONLY : R

      IMPLICIT LOGICAL (L)
      INTEGER KLEVB(KPROMA,KLEVP,NPPM)
      REAL PRXP(KPROMA,0:KFLEV,NPPM)
      REAL PRXPD(KPROMA,0:KFLEV,NPPM)
      REAL PRPRES(KPROMA,KLEVP)
      LOGICAL LDBELO(KPROMA,KLEVP)
      LOGICAL LDBELS(KPROMA,KLEVP)
      LOGICAL LDBLOW(KLEVP)
      LOGICAL LDBLES(KLEVP)
      REAL PCCF(KPROMA,0:KFLEV)
      REAL PCCF5(KPROMA,0:KFLEV)
      REAL PTCCPP(KPROMA,KLEVP)
      REAL ZTCCPP5(KPROMA,KLEVP)
      REAL ZMAXTCC(KPROMA)
      REAL ZMAXTCC5(KPROMA)

!     ------------------------------------------------------------------

!*       1.    POST-PROCESS CLOUD COVER
!              ------------------------


!*       1.0   PRESET

      DO JL  =KSTART,KPROF
        ZTCCPP5(JL,klevp) = 0.
        ZMAXTCC5(JL) = PCCF5(JL,1)
      ENDDO

      DO JLEV=2,KFLEV
        DO JL  =KSTART,KPROF
          IF(PCCF5(JL,JLEV-1).LT.0.)         THEN
            ZX5         = ZTCCPP5(JL,klevp)
            ZTCCPP5 (JL,klevp) = ZX5 + (1.-ZX5)*ZMAXTCC5(JL)
            ZMAXTCC5(JL) = PCCF5(JL,JLEV)
          ELSE
            IF(ZMAXTCC5(JL).LT.PCCF5(JL,JLEV))           THEN
              ZMAXTCC5(JL) = PCCF5(JL,JLEV)
            ENDIF
          ENDIF
        ENDDO
      ENDDO

      DO JL  =KSTART,KPROF
        ZX5        = ZTCCPP5(JL,klevp)
        ZTCCPP5(JL,klevp) = ZX5 + (1.-ZX5)*ZMAXTCC5(JL)
      ENDDO

!*       1.1   INTEGRATE CLOUD COVER

      DO JL  =KSTART,KPROF
        ZX5          = ZTCCPP5(JL,klevp)

        ZX           = (1.-ZMAXTCC5(JL))*PTCCPP(JL,klevp)
        ZMAXTCC (JL) = (1.-ZX5)*PTCCPP(JL,klevp)
        PTCCPP  (JL,klevp) = PTCCPP(JL,klevp) + ZX
      ENDDO

      DO JLEV=2,KFLEV
        DO JL  =KSTART,KPROF
          IF(PCCF5(JL,JLEV-1).LT.0.)         THEN
            PCCF(JL,JLEV)= PCCF(JL,JLEV) + ZMAXTCC(JL)
            ZX = (1.-ZMAXTCC5(JL))*PTCCPP(JL,klevp)
            ZMAXTCC (JL) = (1.-PCCF5(JL,KFLEV))*PTCCPP(JL,klevp)
            PTCCPP  (JL,klevp) = PTCCPP(JL,klevp) + ZX
          ELSE
            IF(ZMAXTCC5(JL).LT.PCCF5(JL,JLEV))           THEN
              PCCF(JL,JLEV) = PCCF(JL,JLEV) + ZMAXTCC(JL)
            ENDIF
          ENDIF
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE PPTCCAD

