      SUBROUTINE PPT(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB,
     &               PRES,PLNPRES,LDBELO,LDBELS,LDBLOW,LDBLES,LDEXTR,
     &               POROG,PRXP,PRXPD,PTSTAR,PT0,PR0,PTF,PTPP)

!**** *PPT* - POST-PROCESS TEMPERATURE.

!     PURPOSE.
!     --------
!           PERFORMS THE VERTICAL INTERPOLATION OF TEMPERATURETO A GIVEN
!       MODEL CO-ORDINATE LEVEL. ALSO EXTRAPOLATES TEMPERATURE
!       BELOW SURFACE AND BOTTOM MODEL LEVEL IF SO REQUESTED.

!**   INTERFACE.
!     ----------
!        *CALL* *PPT(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB,
!                    PLNPRES,POROG,LDBELO,LDBELS,LDBLOW,LDBLES,LDEXTR,
!                    PRXP,PRXPD,PTSTAR,PT0,PTF,PTPP)

!        EXPLICIT ARGUMENTS
!        --------------------

!        KPROMA                    - HORIZONTAL DIMENSION.             (INPUT-C)
!        KSTART                    - START OF WORK.                    (INPUT-C)
!        KPROF                     - DEPTH OF WORK.                    (INPUT-C)
!        KFLEV                     - NUMBER OF INPUT PRESSURE LEVELS   (INPUT-C)
!        KLEVP                     - NUMBER OF OUTPUT PRESSURE LEVELS  (INPUT-C)
!        KLOLEV                    - BEGINING FOR THE INTERPOLATION    (INPUT-C)
!        KLEVB(KPROMA,KLEVP,NPPM)  - INPUT LEVEL JUST BELOW PLNPRES    (INPUT-C)
!                                    (SEE PPFLEV)
!        PLNPRES(KPROMA,KFLEV)     - POST-PROCESS LEVEL PRESSURES (LOG)(INPUT-C)
!        POROG(KPROMA)             - MODEL OROGRAPHY.                  (INPUT-C)
!        LDBELO(KPROMA,KLEVP)      - .TRUE. IF PRESSURE IS UNDER
!                                     LOWEST (FULL) MODEL LEVEL        (INPUT-C)
!        LDBELS(KPROMA,KLEVP)      - .TRUE. IF PRESSURE IS UNDER
!                                     MODEL SURFACE                    (INPUT-C)
!        LDBLOW                    - .TRUE. IF LDBELO(J) IS CONTAINING
!                                    AT LEAST ONE .TRUE.               (INPUT-C)
!        LDBLES                    - .TRUE. IF LDBELS(J) IS CONTAINING
!                                    AT LEAST ONE .TRUE.               (INPUT-C)
!        LDEXTR                    - .TRUE. IF EXTRAPOLATION REQUESTED (INPUT-C)
!        PRXP(KPROMA,0:KFLEV,NPPM) - HALF,FULL AND LN HALF,FULL LEVEL
!                                    PRESSURES (SEE PPINIT)            (INPUT)
!        PRXPD(KPROMA,0:KFLEV,NPPM)- 1./D(P) AND 1./D(LN(P))           (INPUT)
!        PTSTAR(KPROMA)            - SURFACE TEMPERATURE               (INPUT)
!        PT0(KPROMA)               - STANDARD SURFACE TEMPERATURE      (INPUT)
!        PTF(KPROMA,0:KFLEV)       - TEMPERATURE ON FULL INPUT LEVELS. (INPUT)

!        PTPP(KPROMA,KLEVP)        - POST-PROCESSED TEMPERATURE        (OUTPUT)

!     IMPLICIT ARGUMENTS :  CONSTANTS FROM YOMCST AND YOMSTA.
!     --------------------
!     EXTERNALS.
!     ----------
!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 89-01-26
!                   94-11    V.Casse AAD interpolation in logarithm of pressure
!                   95-08    V.Casse AAD consistency with PPGEOP
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NPPM
      USE YOMCST   , ONLY : RG       ,RD
      USE YOMSTA   , ONLY : RDTDZ1
      USE YOMCT0   , ONLY : LOLDPP

      IMPLICIT LOGICAL (L)


      INTEGER KLEVB(KPROMA,KLEVP,NPPM)
      REAL PRES(KPROMA,KLEVP),        PLNPRES(KPROMA,KLEVP)
      REAL PRXP(KPROMA,0:KFLEV,NPPM)
      REAL PRXPD(KPROMA,0:KFLEV,NPPM)
      REAL POROG(KPROMA),             PTSTAR(KPROMA)
      REAL PT0(KPROMA),               PR0(KPROMA,KFLEV)
      LOGICAL LDBELO(KPROMA,KLEVP),   LDBELS(KPROMA,KLEVP)
      LOGICAL LDBLOW(KLEVP),          LDBLES(KLEVP)
      REAL PTF(KPROMA,0:KFLEV),       PTPP(KPROMA,KLEVP)

      REAL ZTF(KPROMA,0:KFLEV),       ZSTZF(KPROMA,0:KFLEV)
      REAL ZALPHA(KPROMA),            ZR0(KPROMA,0:KFLEV)
      REAL ZSTZP(KPROMA,KLEVP),       ZRP(KPROMA,KLEVP)

!     0.    TEMPORARY USAGE OF "OLD" PPT

      IF(LOLDPP) THEN
        CALL PPT_OLD(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB,
     &               PRES,PLNPRES,LDBELO,LDBELS,LDBLOW,LDBLES,LDEXTR,
     &               POROG,PRXP,PRXPD,PTSTAR,PT0,PR0,PTF,PTPP)
        RETURN
      ENDIF  
           

!     ------------------------------------------------------------------
!*    1.    POST-PROCESS TEMPERATURE.
!           -------------------------

      CALL PPSTA('PPREF',KPROMA,KSTART,KPROF,KFLEV+1,1
     &          ,PRXP(1,0,2),PRXP(1,0,4),ZTF,ZSTZF)
      CALL PPSTA('PPREF',KPROMA,KSTART,KPROF,KLEVP,KLOLEV
     &          ,PRES,PLNPRES,PTPP,ZSTZP)

      DO JLEV = 1, KFLEV
        DO JL = KSTART, KPROF
          ZTF(JL,JLEV) = PTF(JL,JLEV)-ZTF(JL,JLEV)*RD/PR0(JL,JLEV)
          ZR0(JL,JLEV) = PR0(JL,JLEV)
        ENDDO
      ENDDO

!*    1.1   PREPARE FOR EXTRAPOLATION ABOVE TOP

      DO JL = KSTART,KPROF
        ZTF(JL,0) = ZTF(JL,1)
        ZR0(JL,0) = ZR0(JL,1)
      ENDDO

!*    1.2   INTERPOLATE R LINEARLY IN P 

      ISLCT=2
      CALL PPINTP(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB,ISLCT,
     &            LDBELO,LDBLOW,PRES,PRXP,PRXPD,ZR0,ZRP)


!*    1.3   INTERPOLATE TEMPERATURE QUADRATICALY IN LOG(P) TO KEEP GEOPOTENTIAL
!*          IN UPPERAIR AND BETWEEN LOWEST LEVEL AND SURFACE.

      DO JLEVP = KLOLEV, KLEVP
        IF (.NOT. LDBLOW(JLEVP)) THEN
          DO JL = KSTART,KPROF
            IBL = KLEVB(JL,JLEVP,4)
            ZXX = (PRXP(JL,IBL,4)-PLNPRES(JL,JLEVP))
     &          / (PRXP(JL,IBL,4)-PRXP(JL,IBL-1,4))
            ZGAM=(PRXP(JL,IBL-1,4)+PRXP(JL,IBL,4)-2.*PRXP(JL,IBL-1,3))
     &          / (PRXP(JL,IBL,4)-PRXP(JL,IBL-1,4))
            PTPP(JL,JLEVP) = PTPP(JL,JLEVP) * RD/ZRP(JL,JLEVP)
     &                     + ZTF(JL,IBL)
     &                     + (ZTF(JL,IBL-1)-ZTF(JL,IBL))
     &                     * (ZXX + 3. * ZGAM * ZXX * (ZXX - 1.))
          ENDDO
        ELSE
          DO JL = KSTART,KPROF
            IF (.NOT.LDBELO(JL,JLEVP)) THEN
              IBL = KLEVB(JL,JLEVP,4)
              ZXX = (PRXP(JL,IBL,4)-PLNPRES(JL,JLEVP))
     &            / (PRXP(JL,IBL,4)-PRXP(JL,IBL-1,4))
              ZGAM=(PRXP(JL,IBL-1,4)+PRXP(JL,IBL,4)-2.*PRXP(JL,IBL-1,3))
     &            / (PRXP(JL,IBL,4)-PRXP(JL,IBL-1,4))
              PTPP(JL,JLEVP) = PTPP(JL,JLEVP) * RD/ZRP(JL,JLEVP)
     &                       + ZTF(JL,IBL)
     &                       + (ZTF(JL,IBL-1)-ZTF(JL,IBL))
     &                       * (ZXX + 3. * ZGAM * ZXX * (ZXX - 1.))
            ELSEIF (LDBELO(JL,JLEVP) .AND. .NOT.LDBELS(JL,JLEVP)) THEN
              ZXX = (PRXP(JL,KFLEV,3)-PLNPRES(JL,JLEVP)) /
     &              (PRXP(JL,KFLEV,3)-PRXP(JL,KFLEV,4))
              PTPP(JL,JLEVP) = PTSTAR(JL)+ZXX*(PTF(JL,KFLEV)-PTSTAR(JL))
            ENDIF
          ENDDO
        ENDIF
      ENDDO

!*       1.4   EXTRAPOLATE TEMPERATURE BELOW SURFACE.

      IF (LDEXTR) THEN
        ZTXX    = 298.0
        ZFI2000 = 2000.0 * RG
        ZFI2500 = 2500.0 * RG
        ZUSDFI  = 1. / (ZFI2500 - ZFI2000)
        ZALPC   = -RDTDZ1 * RD / RG
        DO JL = KSTART, KPROF
          ZXXX = RD * MIN(1., MAX(0., (POROG(JL)-ZFI2000) * ZUSDFI))
          ZALPHA(JL) = MAX(0., ZALPC + ZXXX * MIN(0., ZTXX - PT0(JL))
     &                                      / MAX(POROG(JL), ZFI2000) )
        ENDDO

        DO JLEVP = KLOLEV, KLEVP
          IF (LDBLES(JLEVP)) THEN
            DO JL = KSTART, KPROF
              IF (LDBELS(JL,JLEVP)) THEN
                ZALP = ZALPHA(JL) * (PLNPRES(JL,JLEVP)-PRXP(JL,KFLEV,3))
                PTPP(JL,JLEVP) = PTSTAR(JL) *
     &                       (1. + (1. + (0.5 + ZALP/6.) * ZALP) * ZALP)
              ENDIF
            ENDDO
          ENDIF
        ENDDO
      ELSE
        DO JLEVP = KLOLEV, KLEVP
          IF (LDBLES(JLEVP)) THEN
            DO JL = KSTART, KPROF
              IF (LDBELS(JL,JLEVP)) THEN
                PTPP(JL,JLEVP) = PTF(JL,KFLEV)
              ENDIF
            ENDDO
          ENDIF
        ENDDO
      ENDIF
!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE PPT
