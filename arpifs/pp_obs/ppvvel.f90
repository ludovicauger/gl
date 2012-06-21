      SUBROUTINE PPVVEL(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB,
     &                  PRPRES,LDBELO,LDBLOW,LDBELS,LDBLES,
     &                  PRXP,PRXPD,PDELP,PRDELP,PLNPR,PALPH,PRTGR,
     &                  PUF,PVF,PDIVF,PSPL,PSPM,PVVPP)

!**** *PPVVEL* - POST-PROCESS VERTICAL VELOCITY OMEGA.

!     PURPOSE.
!     --------
!           COMPUTES VERTICAL VELOCITY OMEGA AT FULL LEVELS AND
!       PERFORMS THE VERTICAL INTERPOLATION TO A GIVEN
!       MODEL CO-ORDINATE LEVEL. SETS OMEGA TO 0 IF PRESSURE IS BIGGER
!       THAN THE PRESSURE OF THE LOWER FULL LEVEL .

!**   INTERFACE.
!     ----------
!       *CALL*  *PPVVEL(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB,
!                       PRPRES,LDBELO,LDBLOW,LDBELS,LDBLES,
!                       PRXP,PRXPD,PDELP,PRDELP,PLNPR,PALPH,PRTGR,
!                       PUF,PVF,PDIVF,PSPL,PSPM,PVVPP)

!        EXPLICIT ARGUMENTS
!        --------------------

!        KPROMA                    - HORIZONTAL DIMENSION.             (INPUT-C)
!        KSTART                    - START OF WORK.                    (INPUT-C)
!        KPROF                     - DEPTH OF WORK.                    (INPUT-C)
!        KFLEV                     - NUMBER OF INPUT PRESSURE LEVELS   (INPUT-C)
!        KLEVP                     - NUMBER OF OUTPUT PRESSURE LEVELS  (INPUT-C)
!        KLOLEV                    - BEGINING FOR THE INTERPOLATION    (INPUT-C)
!        KLEVB(KPROMA,KLEVP,NPPM)  - INPUT LEVEL BELOW PRPRES          (INPUT-C)
!                                    (SEE PPFLEV)
!        PRPRES(KPROMA,KLEVP)      -  POST-PROCESSING LEVEL PRESSURES   (INPUT-C)
!        LDBELO(KPROMA,KLEVP)      - .TRUE. IF PRESSURE IS UNDER
!                                     LOWEST MODEL LEVEL               (INPUT-C)
!        LDBLOW(KLEVP)             - .TRUE. IF LOBELO(J) IS CONTAINING
!                                    AT LEAST ONE .TRUE.                            (INPUT-C)
!        LDBELS(KPROMA,KLEVP)      - .TRUE. IF PRESSURE IS UNDER
!                                     MODEL SURFACE                    (INPUT-C)
!        LDBLES(KLEVP)             - .TRUE. IF LDBELS(J) IS CONTAINING
!                                    AT LEAST ONE .TRUE.                            (INPUT-C)
!        PRXP(KPROMA,0:KFLEV,NPPM) - HALF,FULL AND LN HALF,FULL LEVEL
!                                    PRESSURES (SEE PPINIT)            (INPUT)
!        PRXPD(KPROMA,0:KFLEV,NPPM)- 1./D(P) AND 1./D(LN(P))           (INPUT)
!                                    AT LEAST ONE .TRUE.               (INPUT)
!        PDELP (KPROMA,KFLEV)      - HALF LEVEL PRESSURE DIFFERENCE
!                                    ACROSS LAYERS (PREVIOUSLY
!                                    COMPUTED IN GPXYB)                (INPUT)
!        PRDELP(KPROMA,KFLEV)      - THEIR INVERSE (COMPUTED IN GPXYB) (INPUT)
!        PLNPR (KPROMA,KFLEV)      - LOGARITHM OF RATIO OF HALF LEVEL
!                                    PRESSURES (COMPUTED IN GPXYB)     (INPUT)
!        PALPH (KPROMA,KFLEV)      - COEFFICIENTS OF THE HYDROSTATICS
!                                    (COMPUTED IN GPXYB)               (INPUT)
!        PRTGR (KPROMA,KFLEV)      - FOR PRESSURE GRADIENT TERM AND
!                                    ENERGY CONVERSION (SEE GPXYB)     (INPUT)
!        PUF(KPROMA,0:KFLEV)       - U-WIND ON MODEL FULL LEVELS       (INPUT)
!        PVF(KPROMA,0:KFLEV)       - V-WIND ON MODEL FULL LEVELS       (INPUT)
!        PDIVF(KPROMA,KFLEV)       - DIVERGENCE ON MODEL FULL LEVELS   (INPUT)
!        PSPL(KPROMA)              - LONGITUDINAL DERIVATIVE OF PS     (INPUT)
!        PSPM(KPROMA)              - MERIDIONAL DERIVATIVE OF PS       (INPUT)

!        PVVPP(KPROMA,KLEVP)       - POST-PROCESSED VERTICAL VELOCITY  (OUTPUT)

!        IMPLICIT ARGUMENTS :  CONSTANTS FROM YOMGEM.
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.  GPCTY  - COMPUTE OMEGA/P AT FULL LEVELS.
!    ----------   PPINTP - LINEAR INTERPOLATION

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        MATS HAMRUD AND PHILIPPE COURTIER  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 89-01-26
!        MODIFIED : 92-12-02 M.HAMRUD ( EXTRAP. UNDER SURFACE)
!        R. El Khatib : 97-12-23 ZEVT0 ,LRUBC in GPCTY
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NPPM
      USE YOMGEM   , ONLY : VBH      ,VDELB
      USE YOMCT0   , ONLY : LRUBC

      IMPLICIT LOGICAL (L)

      INTEGER KLEVB(KPROMA,KLEVP,NPPM)
      REAL PRPRES(KPROMA,KLEVP)
      REAL PRXP(KPROMA,0:KFLEV,NPPM)
      REAL PRXPD(KPROMA,0:KFLEV,NPPM)
      LOGICAL LDBELS(KPROMA,KLEVP)
      LOGICAL LDBELO(KPROMA,KLEVP)
      LOGICAL LDBLOW(KLEVP)
      LOGICAL LDBLES(KLEVP)
      REAL PLNPR(KPROMA,KFLEV)
      REAL PALPH(KPROMA,KFLEV)
      REAL PDELP(KPROMA,KFLEV)
      REAL PRDELP(KPROMA,KFLEV)
      REAL PRTGR(KPROMA,KFLEV)
      REAL PUF(KPROMA,0:KFLEV)
      REAL PVF(KPROMA,0:KFLEV)
      REAL PDIVF(KPROMA,KFLEV)
      REAL PSPL(KPROMA)
      REAL PSPM(KPROMA)
      REAL PVVPP(KPROMA,KLEVP)

      REAL ZEVEL(KPROMA,0:KFLEV)
      REAL ZVVEL(KPROMA,0:KFLEV)
      REAL ZPSDIV(KPROMA,0:KFLEV)
      REAL ZDIVDP(KPROMA,KFLEV)
      REAL ZEVT0(KPROMA)
!     ------------------------------------------------------------------

!*       1.    POST-PROCESS VERTICAL VELOCITY OMEGA
!              ------------------------------------


!*       1.1   COMPUTE OMEGA/P ON FULL MODEL LEVELS.

      CALL GPCTY (KPROMA,KSTART,KPROF,KFLEV,VDELB,VBH,PUF(1,1),PVF(1,1),
     &            PDIVF,ZEVT0,LRUBC,PDELP,PRDELP,PLNPR,PALPH,PRTGR,
     &            PSPL,PSPM,ZEVEL,ZVVEL(1,1),ZPSDIV,ZDIVDP)

!*       1.2   COMPUTE OMEGA ON FULL LEVELS .

      DO JLEV=1,KFLEV
        DO JL  =KSTART,KPROF
          ZVVEL(JL,JLEV)=PRXP(JL,JLEV,2)*ZVVEL(JL,JLEV)
        ENDDO
      ENDDO

!*       1.3   PREPARE FOR EXTRAPOLATION ABOVE TOP.

      DO JL=KSTART,KPROF
        ZVVEL(JL,0)=0.
      ENDDO

!*       1.4   INTERPOLATE.

      ISLCT=2
      CALL PPINTP(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,
     &            KLEVB,ISLCT,
     &            LDBELO,LDBLOW,PRPRES,PRXP,PRXPD,
     &            ZVVEL,PVVPP)

!*       1.5   CONSTANT EXTRAPOLATION UNDER LOWEST MODEL SURFACE

      DO JLEVP=KLOLEV,KLEVP
        IF (LDBLOW(JLEVP)) THEN
          DO JL=KSTART,KPROF
            IF (LDBELO(JL,JLEVP)) THEN
              PVVPP(JL,JLEVP) = ZVVEL(JL,KFLEV)
            ENDIF
          ENDDO
        ENDIF
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE PPVVEL
