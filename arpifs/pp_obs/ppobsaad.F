      SUBROUTINE PPOBSAAD(CDPAR,KSET,KCOUNT,PRESO,
     &                    POROG,
     &                    PRESH,PRESF,PXP,PXPD,PUF,PVF,PTF,PQF,PO3F,
     &                    PTSTAR,PT0,PLNPR,PALPH,
     &                    PUPP,PVPP,PTPP,PHPP,PQPP,PZPP,PO3PP,
     &                    PRESH5,PRESF5,PXP5,PXPD5,
     &                    PUF5,PVF5,PTF5,PQF5,PO3F5,
     &                    PTSTAR5,PT05,PLNPR5,PALPH5)

!**** PPOBSAAD - ADJOINT OF POST-PROCESSING

!     D. VASILJEVIC          ECMWF           91-01-03

!     PURPOSE
!     -------

!        FIND OUT A GRADIENT WITH RESPECT TO POST-PROCESSED VALUES.

!**   INTERFACE
!     ---------

!        CALL PPOBSAAD(CDPAR,KSET,KCOUNT,PRESO,
!    C                 POROG,
!    O                 PRESH,PRESF,PXP,PXPD,PUF,PVF,PTF,PQF,
!    O                 PTSTAR,PT0,PLNPR,PALPH,
!    I                 PUPP,PVPP,PTPP,PHPP,PZPP,
!    R                 PRESH5,PRESF5,PXP5,PXPD5,PUF5,PVF5,PTF5,PQF5,
!    R                 PTSTAR5,PT05,PLNPR5,PALPH5)
!     WHERE CDPAR    : POST-PROCESSING PARAMETER
!           KSET    : OBS. SET NUMBER
!           KCOUNT  : COUNTER FOR THE PARTICULAR OBS. PARAMETER
!           PRESO   : OBSERVED PRESSURES
!           POROG   : OROGRAPHY
!           PRESH   : GRAD. WITH RESPECT TO HALF LEVELS
!           PRESF   : GRAD. WITH RESPECT TO FULL LEVELS
!           PXP     : GRAD. WITH RESPECT TO PXP5
!           PXPD    : ..................... PXPD5
!           PUF     : GRAD. WITH RESPECT TO U (MODEL VALUES)
!           PVF     :            "          V       "
!           PTF     :            "          T       "
!           PQF     :            "          Q       "
!           PO3F    :            "          O3      "
!           PTSTAR  :            "          PTSTAR5
!           PT0     :            "          PT05
!           PLNPR   :            "          PLNPR5
!           PALPH   :            "          PALPH5
!           PUPP    :            "          U (POST-PROCESSED)
!           PVPP    :            "          V        "
!           PTPP    :            "          T        "
!           PHPP    :            "          RH/PWC   "
!           PQPP    :            "          Q        "
!           PO3PP   :            "          O3       "
!           PZPP    :            "          Z        "
!           PRESH5  : HALF LEVEL PRESSURES
!           PRESF5  : FULL LEVEL PRESSURES
!           PXP5    : INTERMMEDITE ARRAY
!           PXPD5   : ..................
!           PUF5    : U AT MODEL FULL LEVELS
!           PVF5    : V AT MODEL FULL LEVELS
!           PTF5    : T AT MODEL FULL LEVELS
!           PQF5    : Q AT MODEL FULL LEVELS
!           PO3F5   : O3 AT MODEL FULL LEVELS
!           PTSTAR5 : T*
!           PT05    : T0
!           PLNPR5  : LOG. OF THE RATIO OF PRESSURE
!           PALPH5  : COEFFICIENTS OF THE HYDROSTATICS

!        PPOBSAAD IS CALLED FROM SYNOP, AIREP, SATOB, DRIBU, TEMP AND
!     PILOT.


!**   METHOD
!     ------


!**   EXTERNALS
!     ---------

!        PPFLEV  - FIND PRESSURE LEVEL UNDER SPECIFIED PRESSURES
!        PPUVAD  - ADJOINT OF PPUV
!        PPTAD   -      "     PPT
!        PPRHAD  -      "     PPRH
!        PPPWCAD -      "     PPPWC
!        PPGEOPAD-      "     PPGEOP
!        GPRCP   - COMPUTE R, CP AND KAPPA
!        GPRCPAD - COMPUTE R, CP AND KAPPA - ADJOINT

!**   MODIFICATIONS
!     -------------
!     E.Andersson 92-06-22 : Introduce PWC
!     E.Andersson 96-02-07 : Remove 'V'-option
!     E.Andersson 97-11-14 : GOM-variables more flexible

!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEVG   ,NPPM
      USE YOMDIMO  , ONLY : NMXLEN
      USE YOMOBSET , ONLY : MTYPOB   ,MLNSET
      USE YOMLUN   , ONLY : NULERR
      USE YOMCMA   , ONLY : NMXNVO
      USE YOMMVO   , ONLY :
     &            LGOMU    ,LGOMV    ,LGOMT    ,LGOMQ    ,LGOMO3   ,
     &            LGSMU    ,LGSMV    ,LGSMT    ,LGSMQ    ,LGSMO3
      USE YOMCOCTP , ONLY : NSATEM

      IMPLICIT LOGICAL(L)
      CHARACTER*3 CDPAR
      REAL
     & PRESO   (NMXLEN,NMXNVO   ),ZLNPRESO(NMXLEN,NMXNVO   )
     & ,PRESH5  (NMXLEN,0:NFLEVG ),PRESF5  (NMXLEN,  NFLEVG )
     & ,PXP5    (NMXLEN,0:NFLEVG,NPPM),PXPD5   (NMXLEN,0:NFLEVG,NPPM)
      REAL, DIMENSION(NMXLEN,0:NFLEVG) ::
     &      PUF5,PVF5,PTF5,PQF5,PO3F5
      REAL, DIMENSION(NMXLEN,  NFLEVG) ::
     &      PUF ,PVF ,PTF ,PQF ,PO3F
      REAL, DIMENSION(NMXLEN,NMXNVO) ::
     &      PUPP,PVPP,PTPP,PHPP,PQPP,PZPP,PO3PP
      REAL POROG   (NMXLEN           )
     & ,PTSTAR5 (NMXLEN          ),PT05    (NMXLEN          )
     & ,PLNPR5  (NMXLEN,  NFLEVG ),PALPH5  (NMXLEN,  NFLEVG )
      REAL
     & PRESH   (NMXLEN,0:NFLEVG ),PRESF   (NMXLEN,  NFLEVG )
     & ,PXP     (NMXLEN,0:NFLEVG,NPPM),PXPD    (NMXLEN,0:NFLEVG,NPPM)
      REAL PTSTAR  (NMXLEN           ),PT0     (NMXLEN           )
     & ,PLNPR   (NMXLEN,  NFLEVG ),PALPH   (NMXLEN,  NFLEVG )
      INTEGER
     & KCOUNT(NMXLEN),ILEVB (NMXLEN*NMXNVO*NPPM)
      LOGICAL
     & LLBELO(NMXLEN,NMXNVO),LLBELS(NMXLEN,NMXNVO)
     & ,LLBLOW(NMXNVO)       ,LLBLES(NMXNVO)

      REAL ZGRAX1(NMXLEN,0:NFLEVG),ZGRAX2(NMXLEN,0:NFLEVG)
      REAL ZR0(NMXLEN,NFLEVG),ZCP0(NMXLEN,NFLEVG),ZKAP0(NMXLEN,NFLEVG)
      REAL ZR05(NMXLEN,NFLEVG),ZCP05(NMXLEN,NFLEVG)
      REAL ZKAP05(NMXLEN,NFLEVG)
      REAL ZQI5(NMXLEN,NFLEVG),ZQL5(NMXLEN,NFLEVG)
      REAL ZQI (NMXLEN,NFLEVG),ZQL (NMXLEN,NFLEVG)
!*
!     ------------------------------------------------------------------

!        1.       POST-PROCESSING
!                 ---------------

!*          1.1   PREPARATION

!*          1.1.1 MAX. NO. OF LEVELS

      ILEN=MLNSET(KSET)
      IMXCNT = MAXVAL(KCOUNT(1:ILEN))
      IF(IMXCNT.EQ.0) GOTO 2
      IOBSTYPE = MOD(MTYPOB(KSET),100)

!*          1.1.2 FIND OUT PRESSURE LEVEL BELOW SPECIFIED (OBSERVED)
!                 PRESSURES

      CALL PPFLEV(NMXLEN,1,ILEN,NFLEVG,IMXCNT,
     &            PRESO,PRESH5,PRESF5,
     &            ILEVB,
     &            LLBELO,LLBELS,LLBLOW,LLBLES)

!*          1.1.3 ZERO GRADIENTS

      DO JLEV=0,NFLEVG
        DO JOBS=1,ILEN
          ZGRAX1(JOBS,JLEV)=0.
          ZGRAX2(JOBS,JLEV)=0.
        ENDDO
      ENDDO

!*          1.1.4 LN OF OBS. PRESSURES

      IF(CDPAR.EQ.'Z' .OR. CDPAR.EQ.'PWC' .OR. CDPAR.EQ.'T' .OR.
     &   CDPAR.EQ.'U' .OR. CDPAR.EQ.'V') THEN
        DO JLEVP=1,IMXCNT
          DO JL   =1,ILEN
            ZLNPRESO(JL,JLEVP)=LOG(PRESO(JL,JLEVP))
          ENDDO
        ENDDO
      ENDIF

!*          1.1.5 ZERO LIQUID WATER AND ICE AND GRADIENT

      IF (CDPAR.EQ.'Z' .OR. CDPAR.EQ.'T') THEN
        DO JLEV=1,NFLEVG
          DO JOBS=1,ILEN
            ZQI5(JOBS,JLEV)=0.
            ZQL5(JOBS,JLEV)=0.
            ZQI (JOBS,JLEV)=0.
            ZQL (JOBS,JLEV)=0.
            ZR0 (JOBS,JLEV)=0.
            ZCP0(JOBS,JLEV)=0.
            ZKAP0(JOBS,JLEV)=0.
          ENDDO
        ENDDO
      ENDIF

!*          1.2   U AND V CONTRIBUTIONS

      IF(CDPAR.EQ.'U') THEN
        IF(IOBSTYPE.NE.NSATEM .AND. .NOT.(LGOMU.AND.LGOMV))
     &   CALL ABOR1('ERROR PPOBSAAD: U REQUIRES LGOMU AND LGOMV')
        IF(IOBSTYPE.EQ.NSATEM .AND. .NOT.(LGSMU.AND.LGSMV))
     &   CALL ABOR1('ERROR PPOBSAAD: U REQUIRES LGSMU AND LGSMV')

        CALL PPUVAD(NMXLEN,1,ILEN,NFLEVG,IMXCNT,1,ILEVB,
     &              LLBELO,LLBLOW,ZLNPRESO,
     &              PXP,PXPD,ZGRAX1,ZGRAX2,
     &              PUPP,PVPP,
     &              PXP5,PXPD5,PUF5,PVF5)

!*          1.2.1 ACCUMULATE THE GRADIENTS

        DO JLEV = 1,NFLEVG
          DO JOBS = 1,ILEN
            PUF(JOBS,JLEV) = PUF(JOBS,JLEV) + ZGRAX1(JOBS,JLEV)
            PVF(JOBS,JLEV) = PVF(JOBS,JLEV) + ZGRAX2(JOBS,JLEV)
          ENDDO
        ENDDO

!*          1.4   T CONTRIBUTION

      ELSEIF(CDPAR.EQ.'T') THEN
        IF(IOBSTYPE.NE.NSATEM .AND. .NOT.(LGOMT.AND.LGOMQ))
     &   CALL ABOR1('ERROR PPOBSAAD: T REQUIRES LGOMT AND LGOMQ')
        IF(IOBSTYPE.EQ.NSATEM .AND. .NOT.(LGSMT.AND.LGSMQ))
     &   CALL ABOR1('ERROR PPOBSAAD: T REQUIRES LGSMT AND LGSMQ')
        LLEXTR = .TRUE.

        CALL GPRCP(NMXLEN,1,ILEN,NFLEVG,
     &   PQF5(1,1),ZQI5,ZQL5,
     &   ZCP05,ZR05,ZKAP05)
        CALL PPTAD (NMXLEN,1,ILEN,NFLEVG,IMXCNT,1,ILEVB,
     &   PRESO,ZLNPRESO,LLBELO,LLBELS,LLBLOW,LLBLES,LLEXTR,POROG,
     &   PXP,PXPD,PTSTAR,PT0,ZR0,ZGRAX1,PTPP,
     &   PXP5,PXPD5,PTSTAR5,PT05,ZR05,PTF5)
        CALL GPRCPAD(NMXLEN,1,ILEN,NFLEVG,
     &   ZGRAX2(1,1),ZQI,ZQL,
     &   ZCP0,ZR0,ZKAP0,ZCP05,ZR05)

!*          1.4.1 ACCUMULATE THE GRADIENT

        DO JLEV = 1,NFLEVG
          DO JOBS = 1,ILEN
            PTF(JOBS,JLEV) = PTF(JOBS,JLEV) + ZGRAX1(JOBS,JLEV)
            PQF(JOBS,JLEV) = PQF(JOBS,JLEV) + ZGRAX2(JOBS,JLEV)
          ENDDO
        ENDDO

!*          1.5   HUMIDITY

!*          1.5.1 REL. HUMIDITY

      ELSEIF(CDPAR.EQ.'H') THEN
        IF(IOBSTYPE.NE.NSATEM .AND. .NOT.LGOMQ)
     &   CALL ABOR1('ERROR PPOBSAAD: H REQUIRES LGOMQ')
        IF(IOBSTYPE.EQ.NSATEM .AND. .NOT.LGSMQ)
     &   CALL ABOR1('ERROR PPOBSAAD: H REQUIRES LGSMQ')

        ZRHMAX=1.2
        ZRHMIN=-0.2
        CALL PPRHAD(NMXLEN,1,ILEN,NFLEVG,IMXCNT,1,ILEVB,
     &              PRESO,LLBELO,LLBLOW,ZRHMAX,ZRHMIN,
     &              PXP,PXPD,ZGRAX2,ZGRAX1,
     &              PHPP,
     &              PXP5,PXPD5,PTF5,PQF5)

!*          1.5.1.1 ACCUMULATE THE GRADIENT

        DO JLEV = 1,NFLEVG
          DO JOBS = 1,ILEN
            PTF(JOBS,JLEV) = PTF(JOBS,JLEV) + ZGRAX1(JOBS,JLEV)
            PQF(JOBS,JLEV) = PQF(JOBS,JLEV) + ZGRAX2(JOBS,JLEV)
          ENDDO
        ENDDO

!*          1.5.2 Q

      ELSEIF(CDPAR.EQ.'Q') THEN
        IF(IOBSTYPE.NE.NSATEM .AND. .NOT.LGOMQ)
     &   CALL ABOR1('ERROR PPOBSAAD: Q REQUIRES LGOMQ')
        IF(IOBSTYPE.EQ.NSATEM .AND. .NOT.LGSMQ)
     &   CALL ABOR1('ERROR PPOBSAAD: Q REQUIRES LGSMQ')

        CALL PPQAD(NMXLEN,1,ILEN,NFLEVG,IMXCNT,1,ILEVB,
     &             PRESO,LLBELO,LLBLOW,
     &             PXP,PXPD,ZGRAX2,
     &             PQPP,
     &             PXP5,PXPD5,PQF5)

!*          1.5.2.1 ACCUMULATE THE GRADIENT

        DO JLEV = 1,NFLEVG
          DO JOBS = 1,ILEN
            PQF(JOBS,JLEV) = PQF(JOBS,JLEV) + ZGRAX2(JOBS,JLEV)
          ENDDO
        ENDDO

!*          1.5.3   PWC. GIVES PWC FROM P=PRESO TO P=0.

      ELSEIF(CDPAR.EQ.'PWC') THEN
        IF(IOBSTYPE.NE.NSATEM .AND. .NOT.LGOMQ)
     &   CALL ABOR1('ERROR PPOBSAAD: PWC REQUIRES LGOMQ')
        IF(IOBSTYPE.EQ.NSATEM .AND. .NOT.LGSMQ)
     &   CALL ABOR1('ERROR PPOBSAAD: PWC REQUIRES LGSMQ')

        CALL PPPWCAD(NMXLEN,1,ILEN,NFLEVG,IMXCNT,1,ILEVB,
     &               PRESO,ZLNPRESO,LLBELS,LLBLES,
     &               PXP,PXPD,ZGRAX2,
     &               PHPP,
     &               PXP5,PXPD5,PQF5)

!*          1.5.3.1 ACCUMULATE THE GRADIENT

        DO JLEV = 1,NFLEVG
          DO JOBS = 1,ILEN
            PQF(JOBS,JLEV) = PQF(JOBS,JLEV) + ZGRAX2(JOBS,JLEV)
          ENDDO
        ENDDO

!*          1.6   Z CONTRIBUTION

      ELSEIF(CDPAR.EQ.'Z') THEN
        IF(IOBSTYPE.NE.NSATEM .AND. .NOT.(LGOMT.AND.LGOMQ))
     &   CALL ABOR1('ERROR PPOBSAAD: Z REQUIRES LGOMT AND LGOMQ')
        IF(IOBSTYPE.EQ.NSATEM .AND. .NOT.(LGSMT.AND.LGSMQ))
     &   CALL ABOR1('ERROR PPOBSAAD: Z REQUIRES LGSMT AND LGSMQ')
        LLEXTR=.TRUE.
        CALL GPRCP(NMXLEN,1,ILEN,NFLEVG,
     &             PQF5(1,1),ZQI5,ZQL5,
     &             ZCP05,ZR05,ZKAP05)
        CALL PPGEOPAD(NMXLEN,1,ILEN,NFLEVG,IMXCNT,1,ILEVB,
     &    PRESO,ZLNPRESO,LLBELO,LLBELS,LLBLOW,LLBLES,LLEXTR,POROG,
     &          PXP,PXPD,PTSTAR,PT0,ZR0,PLNPR,PALPH,ZGRAX1,
     &          PZPP,
     &          PXP5,PXPD5,PTSTAR5,PT05,ZR05,PLNPR5,PALPH5,PTF5)
        CALL GPRCPAD(NMXLEN,1,ILEN,NFLEVG,
     &               ZGRAX2(1,1),ZQI,ZQL,
     &               ZCP0,ZR0,ZKAP0,ZCP05,ZR05)

!*          1.6.1 ACCUMULATE THE GRADIENT

        DO JLEV = 1,NFLEVG
          DO JOBS = 1,ILEN
            PTF(JOBS,JLEV) = PTF(JOBS,JLEV) + ZGRAX1(JOBS,JLEV)
            PQF(JOBS,JLEV) = PQF(JOBS,JLEV) + ZGRAX2(JOBS,JLEV)
          ENDDO
        ENDDO

!*          1.7   OZON For now, use PPQ awaiting a dedicated routine PPO3
      ELSEIF(CDPAR.EQ.'O3') THEN
        IF(IOBSTYPE.NE.NSATEM .AND. .NOT.LGOMO3)
     &   CALL ABOR1('ERROR PPOBSAAD: O3 REQUIRES LGOMO3')
        IF(IOBSTYPE.EQ.NSATEM .AND. .NOT.LGSMO3)
     &   CALL ABOR1('ERROR PPOBSAAD: O3 REQUIRES LGSMO3')

        CALL PPQAD(NMXLEN,1,ILEN,NFLEVG,IMXCNT,1,ILEVB,
     &             PRESO,LLBELO,LLBLOW,
     &             PXP,PXPD,ZGRAX2,
     &             PO3PP,
     &             PXP5,PXPD5,PO3F5)

!*          1.7.1 ACCUMULATE THE GRADIENT

        DO JLEV = 1,NFLEVG
          DO JOBS = 1,ILEN
            PO3F(JOBS,JLEV) = PO3F(JOBS,JLEV) + ZGRAX2(JOBS,JLEV)
          ENDDO
        ENDDO

!*          1.8   UNKNOWN PARAMETER

      ELSE
        WRITE(NULERR,'('' *** REQUESTED PARAMETER='',A)') CDPAR
        CALL ABOR1('ERROR PPOBSAAD: REQUESTED PARAMETER')
      ENDIF
!*
!     ------------------------------------------------------------------

!        2.       RETURN
!                 ------
 2    CONTINUE
      RETURN
      END SUBROUTINE PPOBSAAD
