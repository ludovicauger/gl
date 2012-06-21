      SUBROUTINE PPGEOP(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB,
     &           PRES,PLNPRES,LDBELO,LDBELS,LDBLOW,LDBLES,LDEXTR,POROG,
     &                  PRXP,PRXPD,PTSTAR,PT0,PR0,PLNPR,PALPH,
     &                  PTF,PZPP)

!**** *PPGEOP* - POST-PROCESS GEOPOTENTIAL.

!     PURPOSE.
!     --------
!           COMPUTES GEOPOTENTIAL AT FULL LEVELS AND
!       PERFORMS THE VERTICAL INTERPOLATION TO A GIVEN
!       MODEL CO-ORDINATE LEVEL. ALSO EXTRAPOLATES GEOPOTENTIAL
!       IF SO REQUESTED. THE INTERPOLATION IS DONE IN TERMS OF
!       GEOPOTENTIAL DEPARTURES FROM THE ICAO STANDARD ATMOSPHERE.

!**   INTERFACE.
!     ----------
!        *CALL* *PPGEOP(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB,
!                PRES,PLNPRES,LDBELO,LDBELS,LDBLOW,LDBLES,LDEXTR,POROG,
!                       PRXP,PRXPD,PTSTAR,PT0,PR0,PLNPR,PALPH,
!                       PTF,PZPP)

!        EXPLICIT ARGUMENTS
!        --------------------

!        KPROMA                    - HORIZONTAL DIMENSION.             (INPUT-C)
!        KSTART                    - START OF WORK.                    (INPUT-C)
!        KPROF                     - DEPTH OF WORK.                    (INPUT-C)
!        KFLEV                     - NUMBER OF INPUT PRESSURE LEVELS   (INPUT-C)
!        KLEVP                     - NUMBER OF OUTPUT PRESSURE LEVELS  (INPUT-C)
!        KLOLEV                    - BEGINING FOR THE INTERPOLATION    (INPUT-C)
!        KLEVB(KPROMA,KLEVP,NPPM)  - INPUT LEVEL BELOW PRES (PLNPRES)  (INPUT-C)
!                                    (SEE PPFLEV)
!        PRES(KPROMA,KLEVP)        - POST-PROCESSING LEVEL PRESSURE    (INPUT-C)
!        PLNPRES(KPROMA,KLEVP)     - LOG(POST-PROCESSING LEVEL PRES.)  (INPUT-C)
!        POROG(KPROMA)             - MODEL OROGRAPHY.                  (INPUT-C)
!        LDBELO(KPROMA,KLEVP)      - .TRUE. IF PRESSURE IS UNDER
!                                     LOWEST (FULL) MODEL LEVEL        (INPUT-C)
!        LDBELS(KPROMA,KLEVP)      - .TRUE. IF PRESSURE IS UNDER
!                                     MODEL SURFACE                    (INPUT-C)
!        LDBLOW(KLEVP)             - .TRUE. IF LDBELO(J) IS CONTAINING
!                                    AT LEAST ONE .TRUE.               (INPUT-C)
!        LDBLES(KLEVP)             - .TRUE. IF LDBELS(J) IS CONTAINING
!                                    AT LEAST ONE .TRUE.               (INPUT-C)
!        LDEXTR                    - .TRUE. IF EXTRAPOLATION REQUESTED (INPUT-C)
!        PRXP(KPROMA,0:KFLEV,NPPM) - HALF,FULL AND LN HALF,FULL LEVEL
!                                    PRESSURES (SEE PPINIT)            (INPUT)
!        PRXPD(KPROMA,0:KFLEV,NPPM)- 1./D(P) AND 1./D(LN(P))           (INPUT)
!        PTSTAR(KPROMA)            - SURFACE TEMPERATURE               (INPUT)
!        PT0(KPROMA)               - STANDARD SURFACE TEMPERATURE      (INPUT)
!        PR0(KPROMA,KFLEV)         - R                                 (INPUT)
!        PLNPR(KPROMA,KFLEV)       - LOGARITHM OF RATIO OF PRESSURE
!                                    (PREVIOUSLY COMPUTED IN GPXYB)    (INPUT)
!        PALPH(KPROMA,KFLEV)       - COEFFICIENTS OF THE HYDROSTATICS
!                                    (PREVIOUSLY COMPUTED IN GPXYB)    (INPUT)
!        PTF(KPROMA,0:KFLEV)       - TEMPERATURE ON FULL INPUT LEVELS. (INPUT)

!        PZPP(KPROMA,KLEVP)        - POST-PROCESSED GEOPOTENTIAL       (OUTPUT)

!        IMPLICIT ARGUMENTS :  CONSTANTS FROM YOMCST,YOMGEM,YOMSTA.
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.  GPGEO  - COMPUTE GEOPOTENTIAL ON HALF LEVELS
!     ----------  PPSTA  - TEMP. AND GEOPOTENTIAL OF THE STANDARD ATM.

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 89-01-26
!        Erik Andersson  920409: PP geop. on full levels, in ln(p).
!                                Integrate and interpolate dep. fr. ICAO
!          "  , J-F. Geleyn      Mod. T*, T0 and alpha below surface.
!        V.Casse         9508  : consistency with PPT
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NPPM
      USE YOMCST   , ONLY : RG       ,RD
      USE YOMSTA   , ONLY : RDTDZ1
      USE YOMCT0   , ONLY : LOLDPP

      IMPLICIT LOGICAL (L)


      INTEGER KLEVB(KPROMA,KLEVP,NPPM)
      REAL    PRES(KPROMA,KLEVP),        PLNPRES(KPROMA,KLEVP)
      REAL    PRXP(KPROMA,0:KFLEV,NPPM), PRXPD(KPROMA,0:KFLEV,NPPM)
      REAL    POROG(KPROMA),             PTSTAR(KPROMA)
      REAL    PT0(KPROMA),               PR0(KPROMA,KFLEV)
      LOGICAL LDBELS(KPROMA,KLEVP),      LDBELO(KPROMA,KLEVP)
      LOGICAL LDBLES(KLEVP),             LDBLOW(KLEVP)
      REAL    PLNPR(KPROMA,KFLEV),       PALPH(KPROMA,KFLEV)
      REAL    PTF(KPROMA,0:KFLEV),       PZPP(KPROMA,KLEVP)

      REAL    ZSTTF(KPROMA,0:KFLEV),     ZSTZF(KPROMA,0:KFLEV)
      REAL    ZFLDH(KPROMA,0:KFLEV),     ZFLDF(KPROMA,0:KFLEV)
      REAL    ZSTTH(KPROMA),             ZSTZH(KPROMA)
      REAL    ZTSTAR(KPROMA),            ZALPHA(KPROMA)
      REAL    ZSTTP(KPROMA,KLEVP),       ZSTZP(KPROMA,KLEVP)

!        0. TEMPORARY CALL OF "OLD" PPGEOP

      IF(LOLDPP) THEN      
        CALL PPGEOP_OLD(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB,
     &           PRES,PLNPRES,LDBELO,LDBELS,LDBLOW,LDBLES,LDEXTR,POROG,
     &                  PRXP,PRXPD,PTSTAR,PT0,PR0,PLNPR,PALPH,
     &                  PTF,PZPP)
        RETURN
      ENDIF  

!     ------------------------------------------------------------------
!*       1.    POST-PROCESS GEOPOTENTIAL.
!              --------------------------

!*       1.1   COMPUTE GEOPOTENTIAL ON MODEL LEVELS. DEP FROM ICAO.
!           ZSTTF FIRST CONTAINS ICAO TEMPERATURES ON FULL LEVELS, THEN
!           IT IS CHANGED TO CONTAIN 'MOIST' DEPARTURES FROM ICAO.

      CALL PPSTA('PPREF',KPROMA,KSTART,KPROF,KFLEV+1,1
     &          ,PRXP(1,0,2),PRXP(1,0,4),ZSTTF,ZSTZF)

      DO JLEV = 1, KFLEV
        DO JL = KSTART, KPROF
          ZSTTF(JL,JLEV) = PTF(JL,JLEV)-ZSTTF(JL,JLEV)*RD/PR0(JL,JLEV)
        ENDDO
      ENDDO

      DO JL = KSTART,KPROF
        ZFLDH(JL,KFLEV) = 0.
      ENDDO
      CALL GPGEO(KPROMA,KSTART,KPROF,KFLEV,ZFLDH,ZFLDF(1,1),ZSTTF(1,1)
     &          ,PR0,PLNPR,PALPH)

      DO JLEV = 1,KFLEV
        DO JL = KSTART,KPROF
          ZSTTF(JL,JLEV) = ZSTTF(JL,JLEV) * PR0(JL,JLEV)
        ENDDO
      ENDDO
      DO JL = KSTART, KPROF
        ZSTTF(JL,0) = ZSTTF(JL,1)
      ENDDO

!*       1.2   INTERPOLATE GEOPOTENTIAL DEPARTURE FROM ICAO.
!*       1.3   INTERPOLATE BETWEEN LOWEST LEVEL AND SURFACE.

      DO JLEVP = KLOLEV, KLEVP
        IF (.NOT. LDBLOW(JLEVP)) THEN
          DO JL = KSTART, KPROF
            IBL = KLEVB(JL,JLEVP,4)
            ZXX = (PRXP(JL,IBL,4)-PLNPRES(JL,JLEVP))
     &          / (PRXP(JL,IBL,4)-PRXP(JL,IBL-1,4))
            ZGAM= (PRXP(JL,IBL-1,4)+PRXP(JL,IBL,4)-2.*PRXP(JL,IBL-1,3))
     &          / (PRXP(JL,IBL,4)-PRXP(JL,IBL-1,4))
            ZVAL= (0.5 + ZGAM * (ZXX - 1.5)) * ZXX
            PZPP(JL,JLEVP) = ZFLDF(JL,IBL) +
     &                      (PRXP(JL,IBL,4)-PLNPRES(JL,JLEVP)) *
     &      ( ZSTTF(JL,IBL) + (ZSTTF(JL,IBL-1)-ZSTTF(JL,IBL)) * ZVAL )
          ENDDO
        ELSE
          DO JL = KSTART, KPROF
            IF (.NOT.LDBELO(JL,JLEVP)) THEN
              IBL = KLEVB(JL,JLEVP,4)
              ZXX = (PRXP(JL,IBL,4)-PLNPRES(JL,JLEVP))
     &            / (PRXP(JL,IBL,4)-PRXP(JL,IBL-1,4))
              ZGAM=(PRXP(JL,IBL-1,4)+PRXP(JL,IBL,4)-2.*PRXP(JL,IBL-1,3))
     &            /(PRXP(JL,IBL,4)-PRXP(JL,IBL-1,4))

              ZVAL= (0.5 + ZGAM * (ZXX - 1.5)) * ZXX
              PZPP(JL,JLEVP) = ZFLDF(JL,IBL) +
     &                        (PRXP(JL,IBL,4)-PLNPRES(JL,JLEVP)) *
     &        ( ZSTTF(JL,IBL) + (ZSTTF(JL,IBL-1)-ZSTTF(JL,IBL)) * ZVAL )
            ELSEIF (LDBELO(JL,JLEVP).AND..NOT.LDBELS(JL,JLEVP) ) THEN
              ZXX = (PRXP(JL,KFLEV,3) - PLNPRES(JL,JLEVP))
     &            / (PRXP(JL,KFLEV,3) - PRXP(JL,KFLEV,4))
              PZPP(JL,JLEVP) = ZXX * ZFLDF(JL,KFLEV)
            ENDIF
          ENDDO
        ENDIF
      ENDDO

!*       1.5   CALCULATE ICAO GEOPOTENTIAL ON PRESSURE LEVELS.
!*          ADD ICAO GEOPOTENTIAL TO THE POST-PROCESSED DEPARTURES.
!*          ALSO CALCULATE ICAO HEIGHTS AT MODEL SURFACE AND
!*          ADD TO POST-PROCESSED GEOPOTENTIAL.

      CALL PPSTA('PPREF',KPROMA,KSTART,KPROF,KLEVP,KLOLEV
     &          ,PRES,PLNPRES,ZSTTP,ZSTZP)

      CALL PPSTA('PPREF',KPROMA,KSTART,KPROF,1,1
     &          ,PRXP(1,KFLEV,1),PRXP(1,KFLEV,3),ZSTTH,ZSTZH)

      DO JLEVP = KLOLEV, KLEVP
        DO JL = KSTART, KPROF
          IF (.NOT.LDBELS(JL,JLEVP)) THEN
            PZPP(JL,JLEVP) = POROG(JL) - ZSTZH(JL)
     &                     + ZSTZP(JL,JLEVP) + PZPP(JL,JLEVP)
          ENDIF
        ENDDO
      ENDDO

!*       1.6   EXTRAPOLATE GEOPOTENTIAL DOWNWARDS.

      IF (LDEXTR) THEN
        ZTX = 290.5
        ZTY = 255.0
        ZDTDZSG = -RDTDZ1/RG
        DO JL = KSTART, KPROF
          IF (PTSTAR(JL).LT.ZTY) THEN
            ZTSTAR(JL) = 0.5 * (ZTY+PTSTAR(JL))
          ELSEIF (PTSTAR(JL).LT.ZTX) THEN
            ZTSTAR(JL) = PTSTAR(JL)
          ELSE
            ZTSTAR(JL) = 0.5 * (ZTX+PTSTAR(JL))
          ENDIF

          ZT0 = ZTSTAR(JL) + ZDTDZSG*POROG(JL)
          IF (ZTX.GT.ZTSTAR(JL) .AND. ZT0.GT.ZTX) THEN
            ZT0 = ZTX
          ELSEIF (ZTX.LE.ZTSTAR(JL) .AND. ZT0.GT.ZTSTAR(JL)) THEN
            ZT0 = ZTSTAR(JL)
          ENDIF

          ZOROG = SIGN(MAX(1.,ABS(POROG(JL))),POROG(JL))
          ZALPHA(JL) = RD * (ZT0-ZTSTAR(JL)) / ZOROG
        ENDDO

        DO JLEVP = KLOLEV, KLEVP
          IF (LDBLES(JLEVP)) THEN
            DO JL = KSTART, KPROF
              IF (LDBELS(JL,JLEVP)) THEN
                ZLNPRT  = PLNPRES(JL,JLEVP)-PRXP(JL,KFLEV,3)
                ZALFLPR = ZALPHA(JL) * ZLNPRT
                PZPP(JL,JLEVP) = POROG(JL) - RD * ZTSTAR(JL) * ZLNPRT *
     &                          (1. + ZALFLPR * (0.5 + ZALFLPR/6.))
              ENDIF
            ENDDO
          ENDIF
        ENDDO
      ELSE
        DO JLEVP = KLOLEV, KLEVP
          IF (LDBLES(JLEVP)) THEN
            DO JL = KSTART, KPROF
              IF (LDBELS(JL,JLEVP)) THEN
                PZPP(JL,JLEVP) = -999999999999.
              ENDIF
            ENDDO
          ENDIF
        ENDDO
      ENDIF
!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE PPGEOP
