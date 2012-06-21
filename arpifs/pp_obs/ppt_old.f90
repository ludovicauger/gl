      SUBROUTINE PPT_OLD(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB,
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
!        EXPLICIT ARGUMENTS
!        --------------------

!        KPROMA                    - HORIZONTAL DIMENSION.             (INPUT-C)
!        KSTART                    - START OF WORK.                    (INPUT-C)
!        KPROF                     - DEPTH OF WORK.                    (INPUT-C)
!        KFLEV                     - NUMBER OF INPUT PRESSURE LEVELS   (INPUT-C)
!        KLEVP                     - NUMBER OF OUTPUT PRESSURE LEVELS  (INPUT-C)
!        KLOLEV                    - BEGINING FOR THE INTERPOLATION    (INPUT-C)
!        KLEVB(KPROMA,KLEVP,NPPM)  - INPUT LEVEL BELOW PRES          (INPUT-C)
!                                    (SEE PPFLEV)
!        PRES(KPROMA,KFLEV)       - POST-PROCESS   LEVEL PRESSURES.   (INPUT-C)
!        PLNPRT(KPROMA,KLEVP)      - PLNPRT(.,JLEVP)=
!                                     LOG(PRES(.,JLEVP)/PSOL)        (INPUT-C)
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
!        MATS HAMRUD AND PHILIPPE COURTIER  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 89-01-26
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NPPM
      USE YOMCST   , ONLY : RG       ,RD
      USE YOMSTA   , ONLY : RDTDZ1

      IMPLICIT LOGICAL (L)
      INTEGER KLEVB(KPROMA,KLEVP,NPPM)
      REAL PRXP(KPROMA,0:KFLEV,NPPM)
      REAL PRXPD(KPROMA,0:KFLEV,NPPM)
      REAL PRES(KPROMA,KLEVP)
      REAL POROG(KPROMA)
      REAL PTSTAR(KPROMA)
      REAL PT0(KPROMA)
      LOGICAL LDBELO(KPROMA,KLEVP)
      LOGICAL LDBELS(KPROMA,KLEVP)
      LOGICAL LDBLOW(KLEVP)
      LOGICAL LDBLES(KLEVP)
      REAL PTF(KPROMA,0:KFLEV)
      REAL PTPP(KPROMA,KLEVP)

      REAL ZALPHA(KPROMA)
!     ------------------------------------------------------------------

!*       1.    POST-PROCESS TEMPERATURE.
!              -------------------------


!*       1.1   PREPARE FOR EXTRAPOLATION ABOVE TOP


      DO JL=KSTART,KPROF
        PTF(JL,0)=PTF(JL,1)
      ENDDO


!*       1.2   INTERPOLATE TEMPERATURE.


      ISLCT=2
      CALL PPINTP(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,
     &            KLEVB,ISLCT,
     &            LDBELO,LDBLOW,PRES,PRXP,PRXPD,
     &            PTF,PTPP)

!*       1.3   INTERPOLATE BETWEEN LOWEST LEVEL AND SURFACE.

      DO JLEVP=KLOLEV,KLEVP
        IF (LDBLOW(JLEVP)) THEN
          DO JL=KSTART,KPROF
            IF (LDBELO(JL,JLEVP).AND..NOT.LDBELS(JL,JLEVP) ) THEN
              ZCOEF=(PRXP(JL,KFLEV,1)-PRES(JL,JLEVP) )/
     &         (PRXP(JL,KFLEV,1)-PRXP(JL,KFLEV,2))
              PTPP(JL,JLEVP)=PTSTAR(JL)+ZCOEF*(PTF(JL,KFLEV)-PTSTAR(JL))
            ENDIF
          ENDDO
        ENDIF
      ENDDO

!*       1.4   EXTRAPOLATE TEMPERATURE BELOW SURFACE.


      IF(LDEXTR) THEN

        ZTX=298.0
        ZFI2000=2000.0*RG
        ZFI2500=2500.0*RG
        ZDFI   =ZFI2500-ZFI2000
        ZUSDFI =1./ZDFI
        ZALPHAC=-RDTDZ1*RD/RG
        DO JL=KSTART,KPROF
          ZTPLAT =MIN(PT0(JL),ZTX)
          ZCOEFPL=MIN(1.,MAX(0.,(POROG(JL)-ZFI2000)*ZUSDFI))
          ZALPHA(JL)=MAX( 0. , ZALPHAC+
     &     (RD*ZCOEFPL*(ZTPLAT-PT0(JL)))/MAX(POROG(JL),ZFI2000) )
        ENDDO

        DO JLEVP=KLOLEV,KLEVP
          IF (LDBLES(JLEVP)) THEN
            DO JL=KSTART,KPROF
              IF (LDBELS(JL,JLEVP)) THEN
                ZLNPRT=LOG(PRES(JL,JLEVP)/PRXP(JL,KFLEV,1))
                ZALFLPR=ZALPHA(JL)*ZLNPRT
                ZALFLP2=ZALFLPR*ZALFLPR
                ZALFLP3=ZALFLP2*ZALFLPR
                PTPP(JL,JLEVP)=
     &           PTSTAR(JL)*(1.+ZALFLPR+0.5*ZALFLP2+1./6.*ZALFLP3)
              ENDIF
            ENDDO
          ENDIF
        ENDDO

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE PPT_OLD
