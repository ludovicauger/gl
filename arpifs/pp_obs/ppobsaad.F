      SUBROUTINE PPOBSAAD(CDPAR,KSET,KCOUNT,PRESO,
     &                    POROG,
     &                    PRESH,PRESF,PXP,PXPD,PUF,PVF,PTF,PQF,
     &                    PTSTAR,PT0,PLNPR,PALPH,
     &                    PUPP,PVPP,PTPP,PHPP,PQPP,PZPP,
     &                    PRESH5,PRESF5,PXP5,PXPD5,PUF5,PVF5,PTF5,PQF5,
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
!           PTSTAR  :            "          PTSTAR5
!           PT0     :            "          PT05
!           PLNPR   :            "          PLNPR5
!           PALPH   :            "          PALPH5
!           PUPP    :            "          U (POST-PROCESSED)
!           PVPP    :            "          V        "
!           PTPP    :            "          T        "
!           PHPP    :            "          RH/PWC   "
!           PQPP    :            "          Q        "
!           PZPP    :            "          Z        "
!           PRESH5  : HALF LEVEL PRESSURES
!           PRESF5  : FULL LEVEL PRESSURES
!           PXP5    : INTERMMEDITE ARRAY
!           PXPD5   : ..................
!           PUF5    : U AT MODEL FULL LEVELS
!           PVF5    : V AT MODEL FULL LEVELS
!           PTF5    : T AT MODEL FULL LEVELS
!           PQF5    : Q AT MODEL FULL LEVELS
!           ZQIF5   : Qi AT MODEL FULL LEVELS
!           ZQLF5   : Ql AT MODEL FULL LEVELS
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
!     EA920622 - Introduce PWC
!     EA960207 - Remove 'V'-option

!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEVG   ,NPPM
      USE YOMDIMO  , ONLY : NMXLEN
      USE YOMCST   , ONLY : R
      USE YOMOBSET , ONLY : MLNSET
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCMA   , ONLY : NMXNVO

      IMPLICIT LOGICAL(L)
      CHARACTER
     & CDPAR*(*)
      REAL
     & PRESO   (NMXLEN,NMXNVO   ),ZLNPRESO(NMXLEN,NMXNVO   )
     & ,PRESH5  (NMXLEN,0:NFLEVG ),PRESF5  (NMXLEN,  NFLEVG )
     & ,PXP5    (NMXLEN,0:NFLEVG,NPPM),PXPD5   (NMXLEN,0:NFLEVG,NPPM)
     & ,PUF5    (NMXLEN,0:NFLEVG ),PVF5    (NMXLEN,0:NFLEVG )
     & ,PTF5    (NMXLEN,0:NFLEVG ),PQF5    (NMXLEN,0:NFLEVG )
     & ,ZQIF5   (NMXLEN,0:NFLEVG ),ZQLF5    (NMXLEN,0:NFLEVG)
     & ,POROG   (NMXLEN          )
     & ,PTSTAR5 (NMXLEN          ),PT05    (NMXLEN          )
     & ,PLNPR5  (NMXLEN,  NFLEVG ),PALPH5  (NMXLEN,  NFLEVG )
      REAL
     & ZGRAX1  (NMXLEN,0:NFLEVG ),ZGRAX2  (NMXLEN,0:NFLEVG )
     & ,PRESH   (NMXLEN,0:NFLEVG ),PRESF   (NMXLEN,  NFLEVG )
     & ,PXP     (NMXLEN,0:NFLEVG,NPPM),PXPD    (NMXLEN,0:NFLEVG,NPPM)
     & ,PUF     (NMXLEN,  NFLEVG ),PVF     (NMXLEN,  NFLEVG )
     & ,PTF     (NMXLEN,  NFLEVG ),PQF     (NMXLEN,  NFLEVG )
     & ,PUPP    (NMXLEN,  NMXNVO ),PVPP    (NMXLEN,  NMXNVO )
     & ,PTPP    (NMXLEN,  NMXNVO ),PHPP    (NMXLEN,  NMXNVO )
     & ,PQPP    (NMXLEN,  NMXNVO ),PZPP    (NMXLEN,  NMXNVO )
     & ,PTSTAR  (NMXLEN          ),PT0     (NMXLEN          )
     & ,PLNPR   (NMXLEN,  NFLEVG ),PALPH   (NMXLEN,  NFLEVG )
      INTEGER
     & KCOUNT(NMXLEN),ILEVB (NMXLEN,NMXNVO,NPPM)
      LOGICAL
     & LLBELO(NMXLEN,NMXNVO),LLBELS(NMXLEN,NMXNVO)
     & ,LLBLOW(NMXNVO)       ,LLBLES(NMXNVO)

      REAL ZR0(NMXLEN,NFLEVG),ZCP0(NMXLEN,NFLEVG),ZKAP0(NMXLEN,NFLEVG)
      REAL ZR05(NMXLEN,NFLEVG),ZCP05(NMXLEN,NFLEVG)
      REAL ZKAP05(NMXLEN,NFLEVG)
      REAL ZQI(NMXLEN,NFLEVG),ZQL(NMXLEN,NFLEVG)
!*
!     ------------------------------------------------------------------

!        1.       POST-PROCESSING
!                 ---------------

!*          1.1   PREPARATION

!*          1.1.1 MAX. NO. OF LEVELS

      IMXCNT = MAXVAL(KCOUNT(1:MLNSET(KSET)))

!*          1.1.2 FIND OUT PRESSURE LEVEL BELOW SPECIFIED (OBSERVED)
!                 PRESSURES

      CALL PPFLEV(NMXLEN,1,MLNSET(KSET),NFLEVG,IMXCNT,
     &            PRESO,PRESH5,PRESF5,
     &            ILEVB,
     &            LLBELO,LLBELS,LLBLOW,LLBLES)

!*          1.1.3 ZERO GRADIENTS

      DO JLEV=0,NFLEVG
        DO JOBS=1,NMXLEN
          ZGRAX1(JOBS,JLEV)=0.
          ZGRAX2(JOBS,JLEV)=0.
        ENDDO
      ENDDO

      IF(CDPAR.EQ.'Z'.OR.CDPAR.EQ.'T') THEN
        DO JLEV=1,NFLEVG
          DO JOBS=1,NMXLEN
            ZR0(JOBS,JLEV)=0.
            ZCP0(JOBS,JLEV)=0.
            ZKAP0(JOBS,JLEV)=0.
          ENDDO
        ENDDO
      ENDIF

!*          1.1.4 LN OF OBS. PRESSURES

      IF(CDPAR.EQ.'Z' .OR. CDPAR.EQ.'PWC' .OR. CDPAR.EQ.'T' .OR.
     &   CDPAR.EQ.'U' .OR. CDPAR.EQ.'V') THEN
        DO JLEVP=1,IMXCNT
          DO JL   =1,NMXLEN
            ZLNPRESO(JL,JLEVP)=LOG(PRESO(JL,JLEVP))
          ENDDO
        ENDDO
      ENDIF

!*          1.2   U AND V CONTRIBUTIONS

      IF(CDPAR.EQ.'U') THEN
        CALL PPUVAD(NMXLEN,1,MLNSET(KSET),NFLEVG,IMXCNT,1,ILEVB,
     &              LLBELO,LLBLOW,ZLNPRESO,
     &              PXP,PXPD,ZGRAX1,ZGRAX2,
     &              PUPP,PVPP,
     &              PXP5,PXPD5,PUF5,PVF5)

!*          1.2.1 ACCUMULATE THE GRADIENTS

        DO JLEV = 1,NFLEVG
          DO JOBS = 1,MLNSET(KSET)
            PUF(JOBS,JLEV) = PUF(JOBS,JLEV) + ZGRAX1(JOBS,JLEV)
            PVF(JOBS,JLEV) = PVF(JOBS,JLEV) + ZGRAX2(JOBS,JLEV)
          ENDDO
        ENDDO

!*          1.4   T CONTRIBUTION

      ELSEIF(CDPAR.EQ.'T') THEN
        LLEXTR = .TRUE.
        CALL GPRCP(NMXLEN,1,MLNSET(KSET),NFLEVG,
     &   PQF5(1,1),ZQIF5(1,1),ZQLF5(1,1),
     &   ZCP05,ZR05,ZKAP05)
        CALL PPTAD (NMXLEN,1,MLNSET(KSET),NFLEVG,IMXCNT,1,ILEVB,
     &   PRESO,ZLNPRESO,LLBELO,LLBELS,LLBLOW,LLBLES,LLEXTR,POROG,
     &   PXP,PXPD,PTSTAR,PT0,ZR0,ZGRAX1,PTPP,
     &   PXP5,PXPD5,PTSTAR5,PT05,ZR05,PTF5)
        CALL GPRCPAD(NMXLEN,1,MLNSET(KSET),NFLEVG,
     &   ZGRAX2(1,1),ZQI(1,1),ZQL(1,1),
     &   ZCP0,ZR0,ZKAP0,ZCP05,ZR05)

!*          1.4.1 ACCUMULATE THE GRADIENT

        DO JLEV = 1,NFLEVG
          DO JOBS = 1,MLNSET(KSET)
            PTF(JOBS,JLEV) = PTF(JOBS,JLEV) + ZGRAX1(JOBS,JLEV)
            PQF(JOBS,JLEV) = PQF(JOBS,JLEV) + ZGRAX2(JOBS,JLEV)
          ENDDO
        ENDDO

!*          1.5   HUMIDITY

!*          1.5.1 REL. HUMIDITY

      ELSEIF(CDPAR.EQ.'H') THEN
        ZRHMAX=1.2
        ZRHMIN=-0.2
        CALL PPRHAD(NMXLEN,1,MLNSET(KSET),NFLEVG,IMXCNT,1,ILEVB,
     &              PRESO,LLBELO,LLBLOW,ZRHMAX,ZRHMIN,
     &              PXP,PXPD,ZGRAX2,ZGRAX1,
     &              PHPP,
     &              PXP5,PXPD5,PTF5,PQF5)

!*          1.5.1.1 ACCUMULATE THE GRADIENT

        DO JLEV = 1,NFLEVG
          DO JOBS = 1,MLNSET(KSET)
            PTF(JOBS,JLEV) = PTF(JOBS,JLEV) + ZGRAX1(JOBS,JLEV)
            PQF(JOBS,JLEV) = PQF(JOBS,JLEV) + ZGRAX2(JOBS,JLEV)
          ENDDO
        ENDDO

!*          1.5.2 Q

      ELSEIF(CDPAR.EQ.'Q') THEN
        CALL PPQAD(NMXLEN,1,MLNSET(KSET),NFLEVG,IMXCNT,1,ILEVB,
     &             PRESO,LLBELO,LLBLOW,
     &             PXP,PXPD,ZGRAX2,
     &             PQPP,
     &             PXP5,PXPD5,PQF5)

!*          1.5.2.1 ACCUMULATE THE GRADIENT

        DO JLEV = 1,NFLEVG
          DO JOBS = 1,MLNSET(KSET)
            PQF(JOBS,JLEV) = PQF(JOBS,JLEV) + ZGRAX2(JOBS,JLEV)
          ENDDO
        ENDDO

!*          1.5.3   PWC. GIVES PWC FROM P=PRESO TO P=0.

      ELSEIF(CDPAR.EQ.'PWC') THEN
        CALL PPPWCAD(NMXLEN,1,MLNSET(KSET),NFLEVG,IMXCNT,1,ILEVB,
     &               PRESO,ZLNPRESO,LLBELS,LLBLES,
     &               PXP,PXPD,ZGRAX2,
     &               PHPP,
     &               PXP5,PXPD5,PQF5)

!*          1.5.3.1 ACCUMULATE THE GRADIENT

        DO JLEV = 1,NFLEVG
          DO JOBS = 1,MLNSET(KSET)
            PQF(JOBS,JLEV) = PQF(JOBS,JLEV) + ZGRAX2(JOBS,JLEV)
          ENDDO
        ENDDO

!*          1.6   Z CONTRIBUTION

      ELSEIF(CDPAR.EQ.'Z') THEN
        LLEXTR=.TRUE.

!*          1.6.2 ADJOINT

        CALL GPRCP(NMXLEN,1,MLNSET(KSET),NFLEVG,
     &             PQF5(1,1),ZQIF5(1,1),ZQLF5(1,1),
     &             ZCP05,ZR05,ZKAP05)
        CALL PPGEOPAD(NMXLEN,1,MLNSET(KSET),NFLEVG,IMXCNT,1,ILEVB,
     &    PRESO,ZLNPRESO,LLBELO,LLBELS,LLBLOW,LLBLES,LLEXTR,POROG,
     &          PXP,PXPD,PTSTAR,PT0,ZR0,PLNPR,PALPH,ZGRAX1,
     &          PZPP,
     &          PXP5,PXPD5,PTSTAR5,PT05,ZR05,PLNPR5,PALPH5,PTF5)
        CALL GPRCPAD(NMXLEN,1,MLNSET(KSET),NFLEVG,
     &               ZGRAX2(1,1),ZQI(1,1),ZQL(1,1),
     &               ZCP0,ZR0,ZKAP0,ZCP05,ZR05)

!*          1.6.3 ACCUMULATE THE GRADIENT

        DO JLEV = 1,NFLEVG
          DO JOBS = 1,MLNSET(KSET)
            PTF(JOBS,JLEV) = PTF(JOBS,JLEV) + ZGRAX1(JOBS,JLEV)
            PQF(JOBS,JLEV) = PQF(JOBS,JLEV) + ZGRAX2(JOBS,JLEV)
          ENDDO
        ENDDO

!*          1.7   UNKNOWN PARAMETER

      ELSE
        WRITE(NULOUT,'('' *** ERROR IN PPOBSAAD'')')
        WRITE(NULOUT,'('' *** REQUESTED PARAMETER='',A)') CDPAR
        CALL ENDRUN
      ENDIF
!*
!     ------------------------------------------------------------------

!        2.       RETURN
!                 ------

      RETURN
      END SUBROUTINE PPOBSAAD

