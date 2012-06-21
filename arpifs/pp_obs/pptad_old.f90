      SUBROUTINE PPTAD_OLD(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB,
     &               PRPRES,POROG,LDBELO,LDBELS,LDBLOW,LDBLES,LDEXTR,
     &               PRXP,PRXPD,PTSTAR,PT0,PTF,
     &               PTPP,
     &               PRXP5,PRXPD5,PTSTAR5,PT05,PTF5)

!**** *PPTAD* - POST-PROCESS TEMPERATURE - ADJOINT.

!     PURPOSE.
!     --------
!           PERFORMS THE VERTICAL INTERPOLATION OF TEMPERATURETO A GIVEN
!       MODEL CO-ORDINATE LEVEL. ALSO EXTRAPOLATES TEMPERATURE
!       BELOW SURFACE AND BOTTOM MODEL LEVEL IF SO REQUESTED.

!**   INTERFACE.
!     ----------
!        *CALL* *PPTAD(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB,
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

      DO JL=KSTART,KPROF
        PTF5(JL,0)=PTF5(JL,1)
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
          ZALPHA(JL)=0.0
          ZCOEFPL=MIN(1.,MAX(0.,(POROG(JL)-ZFI2000)*ZUSDFI))
          ZTPLAT5=MIN(PT05(JL),ZTX)
          ZALPHA5(JL)=MAX(0.,ZALPHAC+(RD*ZCOEFPL*(ZTPLAT5-PT05(JL)))/
     &     MAX(POROG(JL),ZFI2000))

        ENDDO

        DO JLEVP=KLOLEV,KLEVP
          IF(LDBLES(JLEVP)) THEN
            DO JL=KSTART,KPROF
              IF ( LDBELS(JL,JLEVP) ) THEN
                ZLNPRT5=LOG(PRPRES(JL,JLEVP)/PRXP5(JL,KFLEV,1))
                ZALFLPR5=ZALPHA5(JL)*ZLNPRT5
                ZALFLP25=ZALFLPR5*ZALFLPR5
                ZALFLP35=ZALFLP25*ZALFLPR5

                PTSTAR(JL)=PTSTAR(JL)+
     &           (1.+ZALFLPR5+.5*ZALFLP25+1./6.*ZALFLP35)*PTPP(JL,JLEVP)
                ZALFLPR=PTSTAR5(JL)*PTPP(JL,JLEVP)
                ZALFLP2=0.5*PTSTAR5(JL)*PTPP(JL,JLEVP)
                ZALFLP3=1./6.*PTSTAR5(JL)*PTPP(JL,JLEVP)
                PTPP(JL,JLEVP)=0.
                ZALFLPR=ZALFLPR+ZALFLP25*ZALFLP3
                ZALFLP2=ZALFLP2+ZALFLPR5*ZALFLP3
                ZALFLPR=ZALFLPR+2.0*ZALFLPR5*ZALFLP2
                ZALPHA(JL)=ZALPHA(JL)+ZLNPRT5*ZALFLPR
                ZLNPRT=ZALPHA5(JL)*ZALFLPR
                PRXP(JL,KFLEV,1)=PRXP(JL,KFLEV,1)-
     &           1.0/PRXP5(JL,KFLEV,1)*ZLNPRT
              ENDIF
            ENDDO
          ENDIF
        ENDDO

        DO JL=KSTART,KPROF
          ZCOEFPL=MIN(1.,MAX(0.,(POROG(JL)-ZFI2000)*ZUSDFI))

          IF(ZALPHA5(JL).GT.0.0) THEN
            ZTPLAT=RD*ZCOEFPL/MAX(POROG(JL),ZFI2000)*ZALPHA(JL)
            PT0(JL)=PT0(JL)-RD*ZCOEFPL/MAX(POROG(JL),ZFI2000)*
     &              ZALPHA(JL)
          ELSE
            ZTPLAT=0.0
          ENDIF
          IF(PT05(JL).LE.ZTX) THEN
            PT0(JL)=PT0(JL)+ZTPLAT
          ENDIF
        ENDDO

      ENDIF

!*       1.3   INTERPOLATE BETWEEN LOWEST LEVEL AND SURFACE.

      DO JLEVP=KLOLEV,KLEVP
        IF(LDBLOW(JLEVP)) THEN
          DO JL=KSTART,KPROF
            IF ( LDBELO(JL,JLEVP).AND..NOT.LDBELS(JL,JLEVP) ) THEN
              ZCOEF5=(PRXP5(JL,KFLEV,1)-PRPRES(JL,JLEVP) )/
     &         (PRXP5(JL,KFLEV,1)-PRXP5(JL,KFLEV,2))
              PTSTAR(JL)=PTSTAR(JL)+(1.-ZCOEF5)*PTPP(JL,JLEVP)
              ZCOEF=(PTF5(JL,KFLEV)-PTSTAR5(JL))*PTPP(JL,JLEVP)
              PTF(JL,KFLEV)=PTF(JL,KFLEV)+ZCOEF5*PTPP(JL,JLEVP)
              PTPP(JL,JLEVP)=0.
              PRXP(JL,KFLEV,1)=PRXP(JL,KFLEV,1)+
     &         (1./(PRXP5(JL,KFLEV,1)-PRXP5(JL,KFLEV,2))-
     &         (PRXP5(JL,KFLEV,1)-PRPRES(JL,JLEVP) )/
     &         (PRXP5(JL,KFLEV,1)-PRXP5(JL,KFLEV,2))**2)*ZCOEF
              PRXP(JL,KFLEV,2)=PRXP(JL,KFLEV,2)+
     &         (PRXP5(JL,KFLEV,1)-PRPRES(JL,JLEVP) )/
     &         (PRXP5(JL,KFLEV,1)-PRXP5(JL,KFLEV,2))**2*ZCOEF
            ENDIF
          ENDDO
        ENDIF
      ENDDO

!*       1.2   INTERPOLATE TEMPERATURE.


      ISLCT=2
      CALL PPINTPAD(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB,
     &            ISLCT,LDBELO,LDBLOW,PRPRES,PRXP,PRXPD,
     &            PTF,PTPP,PRXP5,PRXPD5,PTF5)

!*       1.1   PREPARE FOR EXTRAPOLATION ABOVE TOP


      DO JL=KSTART,KPROF
        PTF(JL,1)=PTF(JL,1)+PTF(JL,0)
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE PPTAD_OLD


