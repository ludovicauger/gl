      SUBROUTINE PPOBSAAD(KDLEN,CDPAR,KSET,KCOUNT,PRESO,
     &                    POROG,
     &                    PRESH,PRESF,PXP,PXPD,PUF,PVF,PTF,PQF,PO3F,
     &                    PTSTAR,PT0,PLNPR,PALPH,
     &               PUPP,PVPP,PTPP,PRHPP,PPWCPP,PQPP,PZPP,PO3PP,PTO3PP,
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

!        CALL PPOBSAAD(KDLEN,CDPAR,KSET,KCOUNT,PRESO,
!    C                 POROG,
!    O                 PRESH,PRESF,PXP,PXPD,PUF,PVF,PTF,PQF,
!    O                 PTSTAR,PT0,PLNPR,PALPH,
!    I                 PUPP,PVPP,PTPP,PRHPP,PPWCPP,PZPP,
!    R                 PRESH5,PRESF5,PXP5,PXPD5,PUF5,PVF5,PTF5,PQF5,
!    R                 PTSTAR5,PT05,PLNPR5,PALPH5)
!     WHERE KDLEN   : FIRST DIMENSION
!           CDPAR   : PARAMETER FOR POST-PROCESSING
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
!           PRHPP   :            "          RH       "
!           PPWCPP  :            "          PWC      "
!           PQPP    :            "          Q        "
!           PO3PP   :            "          O3       "
!           PTO3PP  :            "          TO3      "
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
!     E.Holm      98-05-08 : Introduce integrated ozone option (TO3)
!     E.Andersson 98-06-11 : Pass dimension as argument

!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEVG   ,NPPM     ,LSPO3
      USE YOMOBSET , ONLY : MTYPOB   ,MLNSET
      USE YOMLUN   , ONLY : NULERR
      USE YOMCMA   , ONLY : NMXNVO
      USE YOMMVO   , ONLY :
     &            LGOMU    ,LGOMV    ,LGOMT    ,LGOMQ    ,LGOMO3   ,
     &            LGSMU    ,LGSMV    ,LGSMT    ,LGSMQ    ,LGSMO3
      USE YOMCOCTP , ONLY : NSATEM

      IMPLICIT NONE
      CHARACTER*3 CDPAR
      INTEGER, INTENT(IN) ::
     &      KDLEN,KSET
      INTEGER, INTENT(IN), DIMENSION(KDLEN) ::
     &      KCOUNT
      REAL, INTENT(IN), DIMENSION(KDLEN,0:NFLEVG ) ::
     &      PRESH5,PUF5,PVF5,PTF5,PQF5,PO3F5
      REAL, INTENT(IN), DIMENSION(KDLEN,0:NFLEVG,NPPM) ::
     &      PXP5,PXPD5
      REAL, INTENT(IN), DIMENSION(KDLEN) ::
     &      POROG,PTSTAR5,PT05
      REAL, INTENT(IN), DIMENSION(KDLEN,NFLEVG) ::
     &      PRESF5,PLNPR5,PALPH5
      REAL, INTENT(IN), DIMENSION(KDLEN,NMXNVO) ::
     &      PRESO
      REAL, INTENT(INOUT), DIMENSION(KDLEN,NMXNVO) ::
     &      PUPP,PVPP,PTPP,PRHPP,PPWCPP,PQPP,PZPP,PO3PP,PTO3PP
      REAL, INTENT(INOUT), DIMENSION(KDLEN,0:NFLEVG ) ::
     &      PRESH
      REAL, INTENT(INOUT), DIMENSION(KDLEN,  NFLEVG ) ::
     &      PUF ,PVF ,PTF ,PQF ,PO3F
      REAL, INTENT(INOUT), DIMENSION(KDLEN,0:NFLEVG,NPPM) ::
     &      PXP ,PXPD
      REAL, INTENT(INOUT), DIMENSION(KDLEN) ::
     &      PTSTAR ,PT0
      REAL, INTENT(INOUT), DIMENSION(KDLEN,NFLEVG) ::
     &      PRESF ,PLNPR ,PALPH

      INTEGER, ALLOCATABLE :: ILEVB (:,:,:)
      LOGICAL, ALLOCATABLE :: LLBELO(:,:),LLBLOW(:)
     &                       ,LLBELS(:,:),LLBLES(:)
      REAL, ALLOCATABLE :: ZLNPRESO(:,:)
      REAL, DIMENSION(KDLEN,NFLEVG) ::
     &      ZR05,ZCP05,ZKAP05,ZQI5,ZQL5
     &     ,ZR0 ,ZCP0 ,ZKAP0 ,ZQI ,ZQL
      REAL, DIMENSION(KDLEN,0:NFLEVG) ::
     &      ZGRAX1,ZGRAX2
      INTEGER ILEN,IMXCNT,IOBSTYPE
     &       ,JLEVP,JLEV,JOBS
      LOGICAL LLEXTR,LLU,LLT,LLQ,LLO3,LLH,LLZ,LLPWC,LLTO3
      REAL ZRHMAX,ZRHMIN
!     ------------------------------------------------------------------
!*    1.  PREPARATION
!*    1.1 MAX. NO. OF LEVELS

      ILEN=MLNSET(KSET)
      IMXCNT = MAXVAL(KCOUNT(1:ILEN))
      IF(IMXCNT.EQ.0) GOTO 9
      IOBSTYPE = MOD(MTYPOB(KSET),100)

      LLU=  CDPAR.EQ.'U'   .OR. CDPAR.EQ.'BG1'
      LLT=  CDPAR.EQ.'T'   .OR. CDPAR.EQ.'BG1' .OR. CDPAR.EQ.'TV1'
      LLQ=  CDPAR.EQ.'Q'   .OR. CDPAR.EQ.'BG1' .OR. CDPAR.EQ.'TV1'
      LLO3=LSPO3 .AND.
     &     (CDPAR.EQ.'O3'  .OR. CDPAR.EQ.'BG1' .OR. CDPAR.EQ.'TV1')
      LLTO3=LSPO3 .AND.
     &     (CDPAR.EQ.'TO3' .OR. CDPAR.EQ.'BG1')
      LLH=  CDPAR.EQ.'H'
      LLZ=  CDPAR.EQ.'Z'   .OR. CDPAR.EQ.'BG1'
      LLPWC=CDPAR.EQ.'PWC' .OR. CDPAR.EQ.'BG1'

      IF(.NOT.ANY((/LLU,LLT,LLQ,LLO3,LLH,LLZ,LLPWC,LLTO3/))) THEN
        WRITE(NULERR,'('' *** REQUESTED PARAMETER='',A)') CDPAR
        CALL ABOR1('ERROR PPOBSAAD: WRONG REQUESTED PARAMETER')
      ENDIF

!*    1.2 FIND OUT PRESSURE LEVEL BELOW SPECIFIED (OBSERVED) PRESSURES

      ALLOCATE(ILEVB(KDLEN,IMXCNT,NPPM))
      ALLOCATE(LLBELO(KDLEN,IMXCNT))
      ALLOCATE(LLBELS(KDLEN,IMXCNT))
      ALLOCATE(LLBLOW(IMXCNT))
      ALLOCATE(LLBLES(IMXCNT))
      CALL PPFLEV(KDLEN,1,ILEN,NFLEVG,IMXCNT,
     &            PRESO,PRESH5,PRESF5,
     &            ILEVB,
     &            LLBELO,LLBELS,LLBLOW,LLBLES)

!*    1.3 LN(P)

      IF(LLZ .OR. LLPWC .OR. LLT .OR. LLU .OR. LLTO3) THEN
        ALLOCATE(ZLNPRESO(KDLEN,IMXCNT))
        DO JLEVP=1,IMXCNT
          IF(CDPAR.EQ.'TV1') THEN
            ZLNPRESO(1:ILEN,JLEVP) = LOG(PRESO(1,JLEVP))
          ELSE
            ZLNPRESO(1:ILEN,JLEVP) = LOG(PRESO(1:ILEN,JLEVP))
          ENDIF
        ENDDO
      ENDIF

!*    1.4 ZERO LIQUID WATER AND ICE AND GRADIENT

      IF (LLZ .OR. LLT) THEN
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
!*    2.  U AND V CONTRIBUTIONS

      IF(LLU) THEN
        ZGRAX1(1:ILEN,0:NFLEVG)=0.
        ZGRAX2(1:ILEN,0:NFLEVG)=0.
        IF(IOBSTYPE.NE.NSATEM .AND. .NOT.(LGOMU.AND.LGOMV))
     &   CALL ABOR1('ERROR PPOBSAAD: U REQUIRES LGOMU AND LGOMV')
        IF(IOBSTYPE.EQ.NSATEM .AND. .NOT.(LGSMU.AND.LGSMV))
     &   CALL ABOR1('ERROR PPOBSAAD: U REQUIRES LGSMU AND LGSMV')

        CALL PPUVAD(KDLEN,1,ILEN,NFLEVG,IMXCNT,1,ILEVB,
     &              LLBELO,LLBLOW,ZLNPRESO,
     &              PXP,PXPD,ZGRAX1,ZGRAX2,
     &              PUPP,PVPP,
     &              PXP5,PXPD5,PUF5,PVF5)

        DO JLEV = 1,NFLEVG
          DO JOBS = 1,ILEN
            PUF(JOBS,JLEV) = PUF(JOBS,JLEV) + ZGRAX1(JOBS,JLEV)
            PVF(JOBS,JLEV) = PVF(JOBS,JLEV) + ZGRAX2(JOBS,JLEV)
          ENDDO
        ENDDO
      ENDIF

!*    4.  TEMPERATURE

      IF(LLT) THEN
        ZGRAX1(1:ILEN,0:NFLEVG)=0.
        ZGRAX2(1:ILEN,0:NFLEVG)=0.
        IF(IOBSTYPE.NE.NSATEM .AND. .NOT.(LGOMT.AND.LGOMQ))
     &   CALL ABOR1('ERROR PPOBSAAD: T REQUIRES LGOMT AND LGOMQ')
        IF(IOBSTYPE.EQ.NSATEM .AND. .NOT.(LGSMT.AND.LGSMQ))
     &   CALL ABOR1('ERROR PPOBSAAD: T REQUIRES LGSMT AND LGSMQ')
        LLEXTR = .TRUE.

        CALL GPRCP(KDLEN,1,ILEN,NFLEVG,
     &   PQF5(1,1),ZQI5,ZQL5,
     &   ZCP05,ZR05,ZKAP05)
        CALL PPTAD (KDLEN,1,ILEN,NFLEVG,IMXCNT,1,ILEVB,
     &   PRESO,ZLNPRESO,LLBELO,LLBELS,LLBLOW,LLBLES,LLEXTR,POROG,
     &   PXP,PXPD,PTSTAR,PT0,ZR0,ZGRAX1,PTPP,
     &   PXP5,PXPD5,PTSTAR5,PT05,ZR05,PTF5)
        CALL GPRCPAD(KDLEN,1,ILEN,NFLEVG,
     &   ZGRAX2(1,1),ZQI,ZQL,
     &   ZCP0,ZR0,ZKAP0,ZCP05,ZR05)

        DO JLEV = 1,NFLEVG
          DO JOBS = 1,ILEN
            PTF(JOBS,JLEV) = PTF(JOBS,JLEV) + ZGRAX1(JOBS,JLEV)
            PQF(JOBS,JLEV) = PQF(JOBS,JLEV) + ZGRAX2(JOBS,JLEV)
          ENDDO
        ENDDO
      ENDIF

!*    5.  HUMIDITY
!*    5.1 REL. HUMIDITY

      IF(LLH) THEN
        ZGRAX1(1:ILEN,0:NFLEVG)=0.
        ZGRAX2(1:ILEN,0:NFLEVG)=0.
        IF(IOBSTYPE.NE.NSATEM .AND. .NOT.LGOMQ)
     &   CALL ABOR1('ERROR PPOBSAAD: H REQUIRES LGOMQ')
        IF(IOBSTYPE.EQ.NSATEM .AND. .NOT.LGSMQ)
     &   CALL ABOR1('ERROR PPOBSAAD: H REQUIRES LGSMQ')

        ZRHMAX=1.2
        ZRHMIN=-0.2
        CALL PPRHAD(KDLEN,1,ILEN,NFLEVG,IMXCNT,1,ILEVB,
     &              PRESO,LLBELO,LLBLOW,ZRHMAX,ZRHMIN,
     &              PXP,PXPD,ZGRAX2,ZGRAX1,
     &              PRHPP,
     &              PXP5,PXPD5,PTF5,PQF5)

        DO JLEV = 1,NFLEVG
          DO JOBS = 1,ILEN
            PTF(JOBS,JLEV) = PTF(JOBS,JLEV) + ZGRAX1(JOBS,JLEV)
            PQF(JOBS,JLEV) = PQF(JOBS,JLEV) + ZGRAX2(JOBS,JLEV)
          ENDDO
        ENDDO
      ENDIF

!*    5.2 Q

      IF(LLQ) THEN
        ZGRAX2(1:ILEN,0:NFLEVG)=0.
        IF(IOBSTYPE.NE.NSATEM .AND. .NOT.LGOMQ)
     &   CALL ABOR1('ERROR PPOBSAAD: Q REQUIRES LGOMQ')
        IF(IOBSTYPE.EQ.NSATEM .AND. .NOT.LGSMQ)
     &   CALL ABOR1('ERROR PPOBSAAD: Q REQUIRES LGSMQ')

        CALL PPQAD(KDLEN,1,ILEN,NFLEVG,IMXCNT,1,ILEVB,
     &             PRESO,LLBELO,LLBLOW,
     &             PXP,PXPD,ZGRAX2,
     &             PQPP,
     &             PXP5,PXPD5,PQF5)

        DO JLEV = 1,NFLEVG
          DO JOBS = 1,ILEN
            PQF(JOBS,JLEV) = PQF(JOBS,JLEV) + ZGRAX2(JOBS,JLEV)
          ENDDO
        ENDDO
      ENDIF

!*    5.3 HUMIDITY, PWC. GIVES PWC FROM P=PRESO TO P=0.

      IF(LLPWC) THEN
        ZGRAX2(1:ILEN,0:NFLEVG)=0.
        IF(IOBSTYPE.NE.NSATEM .AND. .NOT.LGOMQ)
     &   CALL ABOR1('ERROR PPOBSAAD: PWC REQUIRES LGOMQ')
        IF(IOBSTYPE.EQ.NSATEM .AND. .NOT.LGSMQ)
     &   CALL ABOR1('ERROR PPOBSAAD: PWC REQUIRES LGSMQ')

        CALL PPPWCAD(KDLEN,1,ILEN,NFLEVG,IMXCNT,1,ILEVB,
     &               PRESO,ZLNPRESO,LLBELS,LLBLES,
     &               PXP,PXPD,ZGRAX2,
     &               PPWCPP,
     &               PXP5,PXPD5,PQF5)

        DO JLEV = 1,NFLEVG
          DO JOBS = 1,ILEN
            PQF(JOBS,JLEV) = PQF(JOBS,JLEV) + ZGRAX2(JOBS,JLEV)
          ENDDO
        ENDDO
      ENDIF

!*    6.  GEOPOTENTIAL

      IF(LLZ) THEN
        ZGRAX1(1:ILEN,0:NFLEVG)=0.
        ZGRAX2(1:ILEN,0:NFLEVG)=0.
        IF(IOBSTYPE.NE.NSATEM .AND. .NOT.(LGOMT.AND.LGOMQ))
     &   CALL ABOR1('ERROR PPOBSAAD: Z REQUIRES LGOMT AND LGOMQ')
        IF(IOBSTYPE.EQ.NSATEM .AND. .NOT.(LGSMT.AND.LGSMQ))
     &   CALL ABOR1('ERROR PPOBSAAD: Z REQUIRES LGSMT AND LGSMQ')
        LLEXTR=.TRUE.
        CALL GPRCP(KDLEN,1,ILEN,NFLEVG,
     &             PQF5(1,1),ZQI5,ZQL5,
     &             ZCP05,ZR05,ZKAP05)
        CALL PPGEOPAD(KDLEN,1,ILEN,NFLEVG,IMXCNT,1,ILEVB,
     &    PRESO,ZLNPRESO,LLBELO,LLBELS,LLBLOW,LLBLES,LLEXTR,POROG,
     &          PXP,PXPD,PTSTAR,PT0,ZR0,PLNPR,PALPH,ZGRAX1,
     &          PZPP,
     &          PXP5,PXPD5,PTSTAR5,PT05,ZR05,PLNPR5,PALPH5,PTF5)
        CALL GPRCPAD(KDLEN,1,ILEN,NFLEVG,
     &               ZGRAX2(1,1),ZQI,ZQL,
     &               ZCP0,ZR0,ZKAP0,ZCP05,ZR05)

        DO JLEV = 1,NFLEVG
          DO JOBS = 1,ILEN
            PTF(JOBS,JLEV) = PTF(JOBS,JLEV) + ZGRAX1(JOBS,JLEV)
            PQF(JOBS,JLEV) = PQF(JOBS,JLEV) + ZGRAX2(JOBS,JLEV)
          ENDDO
        ENDDO
      ENDIF

!*    7.  OZON
!*    7.1 INTERPOLATED OZONE
!*        For now, use PPQAD awaiting a dedicated routine PPO3AD

      IF(LLO3) THEN
        ZGRAX2(1:ILEN,0:NFLEVG)=0.
        IF(IOBSTYPE.NE.NSATEM .AND. .NOT.LGOMO3)
     &     CALL ABOR1('ERROR PPOBSAAD: O3 REQUIRES LGOMO3')
        IF(IOBSTYPE.EQ.NSATEM .AND. .NOT.LGSMO3)
     &     CALL ABOR1('ERROR PPOBSAAD: O3 REQUIRES LGSMO3')

        CALL PPQAD(KDLEN,1,ILEN,NFLEVG,IMXCNT,1,ILEVB,
     &             PRESO,LLBELO,LLBLOW,
     &             PXP,PXPD,ZGRAX2,
     &             PO3PP,
     &             PXP5,PXPD5,PO3F5)

        DO JLEV = 1,NFLEVG
          DO JOBS = 1,ILEN
            PO3F(JOBS,JLEV) = PO3F(JOBS,JLEV) + ZGRAX2(JOBS,JLEV)
          ENDDO
        ENDDO

!*    7.2 INTEGRATED OZONE
!*        For now, use PPPWCAD awaiting a dedicated routine PPTO3AD
      ELSEIF(CDPAR.EQ.'TO3') THEN
        ZGRAX2(1:ILEN,0:NFLEVG)=0.
        IF(IOBSTYPE.NE.NSATEM .AND. .NOT.LGOMO3)
     &     CALL ABOR1('ERROR PPOBSAAD: TO3 REQUIRES LGOMO3')
        IF(IOBSTYPE.EQ.NSATEM .AND. .NOT.LGSMO3)
     &     CALL ABOR1('ERROR PPOBSAAD: TO3 REQUIRES LGSMO3')

        CALL PPPWCAD(KDLEN,1,ILEN,NFLEVG,IMXCNT,1,ILEVB,
     &               PRESO,ZLNPRESO,LLBELS,LLBLES,
     &               PXP,PXPD,ZGRAX2,
     &               PO3PP,
     &               PXP5,PXPD5,PO3F5)

        DO JLEV = 1,NFLEVG
          DO JOBS = 1,ILEN
            PO3F(JOBS,JLEV) = PO3F(JOBS,JLEV) + ZGRAX2(JOBS,JLEV)
          ENDDO
        ENDDO
      ENDIF

!*    9.  FINALLY, DEALLOCATE AND RETURN

      DEALLOCATE(ILEVB)
      DEALLOCATE(LLBELO)
      DEALLOCATE(LLBELS)
      DEALLOCATE(LLBLOW)
      DEALLOCATE(LLBLES)
      IF(ALLOCATED(ZLNPRESO)) DEALLOCATE(ZLNPRESO)

 9    CONTINUE
      RETURN
      END SUBROUTINE PPOBSAAD
