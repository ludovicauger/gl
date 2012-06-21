      SUBROUTINE PPTTL_OLD(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB,
     &               PRPRES,POROG,LDBELO,LDBELS,LDBLOW,LDBLES,LDEXTR,
     &               PRXP,PRXPD,PTSTAR,PT0,PTF,
     &               PTPP,
     &               PRXP5,PRXPD5,PTSTAR5,PT05,PTF5)

!**** *PPTTL* - POST-PROCESS TEMPERATURE - TANGENT LINEAR.

!     PURPOSE.
!     --------
!           PERFORMS THE VERTICAL INTERPOLATION OF TEMPERATURETO A GIVEN
!       MODEL CO-ORDINATE LEVEL. ALSO EXTRAPOLATES TEMPERATURE
!       BELOW SURFACE AND BOTTOM MODEL LEVEL IF SO REQUESTED.

!**   INTERFACE.
!     ----------
!        *CALL* *PPTTL(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB,
!                    PRPRES,POROG,LDBELO,LDBELS,LDBLOW,LDBLES,LDEXTR,
!                    PRXP,PRXPD,PTSTAR,PT0,
!                    PTF,PTPP,PRXP5,PRXPD5,PTSTAR5,PT05,PTF5)


!        EXPLICIT ARGUMENTS
!        --------------------

!        KPROMA                    - HORIZONTAL DIMENSION.             (INPUT-C)
!        KSTART                    - START OF WORK.                    (INPUT-C)
!        KPROF                     - DEPTH OF WORK.                    (INPUT-C)
!        KFLEV                     - NUMBER OF INPUT PRESSURE LEVELS   (INPUT-C)
!        KLEVP                     - NUMBER OF OUTPUT PRESSURE LEVELS  (INPUT-C)
!        KLEVB(KPROMA,KLEVP,NPPM)  - INPUT LEVEL BELOW PRPRES          (INPUT-C)
!                                    (SEE PPFLEV)
!        PRPRES(KPROMA,KFLEV)       - POST-PROCESS   LEVEL PRESSURES.   (INPUT-C)
!        PLNPRT(KPROMA,KLEVP)      - PLNPRT(.,JLEVP)=
!                                     LOG(PRPRES(.,JLEVP)/PSOL)        (INPUT-C)
!        POROG(KPROMA)             - MODEL OROGRAPHY.                  (INPUT-C)
!        LDBELO(KPROMA,KLEVP)      - .TRUE. IF PRESSURE IS UNDER
!                                     LOWEST (FULL) MODEL LEVEL        (INPUT-C)
!        LDBELS(KPROMA,KLEVP)      - .TRUE. IF PRESSURE IS UNDER
!                                     MODEL SURFACE                    (INPUT-C)
!        LDBLOW(KLEVP)             - FIRST LEVEL OF LDBELO CONTAINING
!                                    AT LEAST ONE .TRUE.               (INPUT-C)
!        LDBLES(KLEVP)             - FIRST LEVEL OF LDBELS CONTAINING
!                                    AT LEAST ONE .TRUE.               (INPUT-C)
!        LDEXTR                    - .TRUE. IF EXTRAPOLATION REQUESTED (INPUT-C)
!        PRXP(KPROMA,0:KFLEV,NPPM) - HALF,FULL AND LN HALF,FULL LEVEL
!                                    PRESSURES (SEE PPINIT)            (INPUT)
!        PRXPD(KPROMA,0:KFLEV,NPPM)- 1./D(P) AND 1./D(LN(P))           (INPUT)
!        PTSTAR(KPROMA)            - SURFACE TEMPERATURE               (INPUT)
!        PT0(KPROMA)               - STANDARD SURFACE TEMPERATURE      (INPUT)
!        PTF(KPROMA,0:KFLEV)       - TEMPERATURE ON FULL INPUT LEVELS. (INPUT)

!        PTPP(KPROMA,KLEVP)        - POST-PROCESSED TEMPERATURE        (OUTPUT)

!        PRXP5(KPROMA,0:KFLEV,NPPM)- HALF,FULL AND LN HALF,FULL LEVEL
!                                    PRESSURES (SEE PPINIT)            (INPUT-T)
!        PRXPD5(KPROMA,0:KFLEV,NPPM)- 1./D(P) AND 1./D(LN(P))          (INPUT-T)
!        PTSTAR5(KPROMA)           - SURFACE TEMPERATURE               (INPUT-T)
!        PT05(KPROMA)              - STANDARD SURFACE TEMPERATURE      (INPUT-T)
!        PTF5(KPROMA,0:KFLEV)      - TEMPERATURE ON FULL INPUT LEVELS. (INPUT-T)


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
!        MATS HAMRUD  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 91-01-16
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NPPM
      USE YOMCST   , ONLY : RG       ,RD
      USE YOMSTA   , ONLY : RDTDZ1

      IMPLICIT LOGICAL (L)
      INTEGER KLEVB(KPROMA,KLEVP,NPPM)
      REAL PRPRES(KPROMA,KLEVP)
      REAL POROG(KPROMA)
      LOGICAL LDBELO(KPROMA,KLEVP)
      LOGICAL LDBLOW(KLEVP)
      LOGICAL LDBELS(KPROMA,KLEVP)
      LOGICAL LDBLES(KLEVP)
      REAL PRXP(KPROMA,0:KFLEV,NPPM)
      REAL PRXPD(KPROMA,0:KFLEV,NPPM)
      REAL PTSTAR(KPROMA)
      REAL PT0(KPROMA)
      REAL PTF(KPROMA,0:KFLEV)
      REAL PTPP(KPROMA,KLEVP)
      REAL PRXP5(KPROMA,0:KFLEV,NPPM)
      REAL PRXPD5(KPROMA,0:KFLEV,NPPM)
      REAL PTSTAR5(KPROMA)
      REAL PT05(KPROMA)
      REAL PTF5(KPROMA,0:KFLEV)

      REAL ZALPHA(KPROMA)
      REAL ZALPHA5(KPROMA)
!     ------------------------------------------------------------------

!*       1.    POST-PROCESS TEMPERATURE.
!              -------------------------


!*       1.1   PREPARE FOR EXTRAPOLATION ABOVE TOP


      DO JL=KSTART,KPROF
        PTF5(JL,0)=PTF5(JL,1)
        PTF(JL,0)=PTF(JL,1)
      ENDDO


!*       1.2   INTERPOLATE TEMPERATURE.


      ISLCT=2
      CALL PPINTPTL(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB,
     &            ISLCT,LDBELO,LDBLOW,PRPRES,PRXP,PRXPD,
     &            PTF,PTPP,PRXP5,PRXPD5,PTF5)

!*       1.3   INTERPOLATE BETWEEN LOWEST LEVEL AND SURFACE.

      DO JLEVP=KLOLEV,KLEVP
        IF(LDBLOW(JLEVP)) THEN
          DO JL=KSTART,KPROF
            IF ( LDBELO(JL,JLEVP).AND..NOT.LDBELS(JL,JLEVP) ) THEN
              ZCOEF5=(PRXP5(JL,KFLEV,1)-PRPRES(JL,JLEVP) )/
     &         (PRXP5(JL,KFLEV,1)-PRXP5(JL,KFLEV,2))
              ZCOEF=PRXP(JL,KFLEV,1)/
     &         (PRXP5(JL,KFLEV,1)-PRXP5(JL,KFLEV,2))-
     &         (PRXP5(JL,KFLEV,1)-PRPRES(JL,JLEVP) )/
     &         (PRXP5(JL,KFLEV,1)-PRXP5(JL,KFLEV,2))**2*
     &         (PRXP(JL,KFLEV,1)-PRXP(JL,KFLEV,2))
              PTPP(JL,JLEVP)=ZCOEF*(PTF5(JL,KFLEV)-PTSTAR5(JL))+
     &         PTSTAR(JL)+ZCOEF5*(PTF(JL,KFLEV)-PTSTAR(JL))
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
          ZCOEFPL=MIN(1.,MAX(0.,(POROG(JL)-ZFI2000)*ZUSDFI))
          ZTPLAT5=MIN(PT05(JL),ZTX)
          ZALPHA5(JL)=ZALPHAC+(RD*ZCOEFPL*(ZTPLAT5-PT05(JL)))/
     &     MAX(POROG(JL),ZFI2000)

          IF(PT05(JL).GT.ZTX) THEN
            ZTPLAT=0.0
          ELSE
            ZTPLAT=PT0(JL)
          ENDIF
          IF(ZALPHA5(JL).GT.0.0) THEN
            ZALPHA(JL)=(RD*ZCOEFPL*(ZTPLAT-PT0(JL)))/
     &                 MAX(POROG(JL),ZFI2000)
          ELSE
            ZALPHA(JL)=0.0
          ENDIF
        ENDDO

        DO JLEVP=KLOLEV,KLEVP
          IF(LDBLES(JLEVP)) THEN
            DO JL=KSTART,KPROF
              IF ( LDBELS(JL,JLEVP) ) THEN
                ZLNPRT5=LOG(PRPRES(JL,JLEVP)/PRXP5(JL,KFLEV,1))
                ZALFLPR5=ZALPHA5(JL)*ZLNPRT5
                ZALFLP25=ZALFLPR5*ZALFLPR5
                ZALFLP35=ZALFLP25*ZALFLPR5

                ZLNPRT=-1.0/PRXP5(JL,KFLEV,1)*PRXP(JL,KFLEV,1)
                ZALFLPR=ZALPHA(JL)*ZLNPRT5+ZALPHA5(JL)*ZLNPRT
                ZALFLP2=2.0*ZALFLPR5*ZALFLPR
                ZALFLP3=ZALFLP25*ZALFLPR+ZALFLP2*ZALFLPR5
                PTPP(JL,JLEVP)=PTSTAR(JL)*
     &           (1.+ZALFLPR5+.5*ZALFLP25+1./6.*ZALFLP35)
     &           +PTSTAR5(JL)*(ZALFLPR+0.5*ZALFLP2+1./6.*ZALFLP3)
              ENDIF
            ENDDO
          ENDIF
        ENDDO

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE PPTTL_OLD

