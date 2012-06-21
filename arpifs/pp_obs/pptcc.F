      SUBROUTINE PPTCC(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB,
     &                 PRPRES,LDBELO,LDBELS,LDBLOW,LDBLES,
     &                 PRXP,PRXPD,PCCF,
     &                 PTCCPP)

!**** *PPTCC* - POST-PROCESS TOTAL CLOUD COVER

!     PURPOSE.
!     --------

!        PERFORMS THE VERTICAL INTEGRATION OF CLOUD COVER

!**   INTERFACE.
!     ----------
!        *CALL* *PPTCC(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB,
!                      PRPRES,LDBELO,LDBELS,LDBLOW,LDBLES,
!                      PRXP,PRXPD,
!                      PCCF,PTCCPP)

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
!        Ad Stoffelen   Friday 13/08/93  Debugging!
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NPPM
      USE YOMLUN   , ONLY : NULOUT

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
      REAL PTCCPP(KPROMA,KLEVP)
      REAL ZMAXTCC(KPROMA)

!     ------------------------------------------------------------------

!*       1.    POST-PROCESS CLOUD COVER
!              ------------------------


!*       1.0   PRESET

      IF( KLEVP.NE.KLOLEV )THEN
        WRITE(NULOUT,*) ' PPTCC: NOT ONE TCC PER PROFILE!',
     &    KLEVP, KLOLEV
        CALL ENDRUN
      ENDIF
      DO JL = KSTART, KPROF
        PTCCPP(JL,KLEVP) = 0.
        ZMAXTCC(JL) = PCCF(JL,1)
      ENDDO

!*       1.1   INTEGRATE CLOUD COVER

      DO JLEV = 2, KFLEV
        DO JL = KSTART, KPROF
          IF( PCCF(JL,JLEV-1).LT.0. )THEN
            ZX = PTCCPP(JL,KLEVP)
            PTCCPP (JL,KLEVP) = ZX + (1.-ZX)*ZMAXTCC(JL)
            ZMAXTCC(JL) = PCCF(JL,JLEV)
          ELSE
            IF( ZMAXTCC(JL).LT.PCCF(JL,JLEV) )THEN
              ZMAXTCC(JL) = PCCF(JL,JLEV)
            ENDIF
          ENDIF
        ENDDO
      ENDDO

      DO JL = KSTART, KPROF
        ZX = PTCCPP(JL,KLEVP)
        PTCCPP(JL,KLEVP) = ZX + (1.-ZX)*ZMAXTCC(JL)
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE PPTCC

