      SUBROUTINE PPOBSA(CDPAR,KSET,KCOUNT,PRESO,
     &                  POROG,
     &                  PRESH5,PRESF5,PXP5,PXPD5,PUF5,PVF5,PTF5,PQF5,
     &                  PTSTAR5,PT05,PLNPR5,PALPH5,
     &                  PUPP,PVPP,PTPP,PHPP,PQPP,PZPP)

!**** PPOBSA - POST-PROCESSING

!     D. VASILJEVIC          ECMWF           91-01-03

!     PURPOSE
!     -------

!        FIND OUT AN EQUIVALENT MODEL PARAMETER FOR A GIVEN OBSERVED.

!**   INTERFACE
!     ---------

!        CALL PPOBSA(CDPAR,KSET,KCOUNT,PRESO,
!    C               POROG,
!    I               PRESH5,PRESF5,PXP5,PXPD5,PUF5,PVF5,PTF5,PQF5,
!    I               PTSTAR5,PT05,PLNPR5,PALPH5,
!    O               PUPP,PVPP,PHPP,PZPP)
!     WHERE CDPAR    : PARAMETER FOR POST-PROCESSING
!           KSET    : OBS. SET NUMBER
!           KCOUNT  : COUNTER FOR THE PARTICULAR OBS. PARAMETER
!           PRESO   : OBSERVED PRESSURES
!           POROG   : OROGRAPHY
!           PRESH5  : HALF LEVEL PRESSURES
!           PRESF5  : FULL LEVEL PRESSURES
!           PXP5    : INTERMEDIATE ARRAY
!           PXPD5   : ..................
!           PUF5    : U AT MODEL FULL LEVELS
!           PVF5    : V AT MODEL FULL LEVELS
!           PTF5    : T AT MODEL FULL LEVELS
!           PQF5    : Q AT MODEL FULL LEVELS
!           PTSTAR5 : T*
!           PT05    : T0
!           PLNPR5  : LOG. OF THE RATIO OF PRESSURE
!           PALPH5  : COEFFICIENTS OF THE HYDROSTATICS
!           PUPP    : U (POST-PROCESSED)
!           PVPP    : V        "
!           PTPP    : T        "
!           PHPP    : RH/PWC   "
!           PQPP    : Q        "
!           PZPP    : Z        "

!        PPOBSA IS CALLED FROM SURFACEO AND UPPERAIR.
!     PILOT.

!**   METHOD
!     ------

!        CALL TO AN APPROPIRIATE POST-PROCESSING ROUTINE

!**   EXTERNALS
!     ---------

!        PPFLEV  - FIND PRESSURE LEVEL UNDER SPECIFIED PRESSURES
!        PPUV    - U,V POST-PROCESSING
!        PPT     - T         "
!        PPRH    - RH        "
!        PPRQ    - Q         "
!        PPPWC   - PWC       "
!        PPGEOP  - Z         "
!        GPRCP   - COMPUTE R, CP AND KAPPA

!**   MODIFICATIONS
!     -------------
!     910103 D.VASILJEVIC ORIGINAL
!     920622 EA           Introduce PWC
!     9601   VC           Cleaning
!     ------------------------------------------------------------------
!     EA960207 - Remove 'V'-option

      USE YOMDIM   , ONLY : NFLEVG   ,NPPM
      USE YOMDIMO  , ONLY : NMXLEN
      USE YOMOBSET , ONLY : MLNSET
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCMA   , ONLY : NMXNVO

      IMPLICIT LOGICAL(L)

      CHARACTER CDPAR*(*)
      INTEGER KCOUNT(NMXLEN         )
      REAL    PRESO (NMXLEN,  NMXNVO),    POROG (NMXLEN          )
      REAL    PRESH5(NMXLEN,0:NFLEVG ),    PRESF5(NMXLEN,  NFLEVG  )
      REAL    PUF5  (NMXLEN,0:NFLEVG ),    PVF5  (NMXLEN,0:NFLEVG  )
      REAL    PTF5  (NMXLEN,0:NFLEVG ),    PQF5  (NMXLEN,0:NFLEVG  )
      REAL    PXP5  (NMXLEN,0:NFLEVG,NPPM),PXPD5 (NMXLEN,0:NFLEVG,NPPM)
      REAL    PTSTAR5(NMXLEN        ),    PT05  (NMXLEN          )
      REAL    PLNPR5(NMXLEN,  NFLEVG ),    PALPH5(NMXLEN,  NFLEVG  )
      REAL    PUPP  (NMXLEN,  NMXNVO),    PVPP  (NMXLEN,  NMXNVO )
      REAL    PTPP  (NMXLEN,  NMXNVO),    PHPP  (NMXLEN,  NMXNVO )
      REAL    PQPP  (NMXLEN,  NMXNVO),    PZPP  (NMXLEN,  NMXNVO )

      INTEGER ILEVB (NMXLEN,  NMXNVO,NPPM)
      LOGICAL LLBELO(NMXLEN,  NMXNVO),    LLBLOW(NMXNVO)
      LOGICAL LLBELS(NMXLEN,  NMXNVO),    LLBLES(NMXNVO)

      REAL ZLNPRESO(NMXLEN,NMXNVO)
      REAL ZR05(NMXLEN,NFLEVG), ZCP05(NMXLEN,NFLEVG)
      REAL ZKAP05(NMXLEN,NFLEVG)
      REAL ZQI(NMXLEN,NFLEVG),  ZQL(NMXLEN,NFLEVG)
!     ------------------------------------------------------------------
!*    1.  PREPARATION
!*    1.1 MAX. NO. OF LEVELS

      IMXCNT = MAXVAL(KCOUNT(1:MLNSET(KSET)))
      IF (IMXCNT.NE.0) THEN

!*    1.2 FIND OUT PRESSURE LEVEL BELOW SPECIFIED (OBSERVED) PRESSURES

        CALL PPFLEV(NMXLEN,1,MLNSET(KSET),NFLEVG,IMXCNT,
     &   PRESO,PRESH5,PRESF5,
     &   ILEVB,
     &   LLBELO,LLBELS,LLBLOW,LLBLES)

!*    1.3 LN(P)

        IF (CDPAR.EQ.'Z' .OR. CDPAR.EQ.'PWC' .OR.
     &   CDPAR.EQ.'U' .OR. CDPAR.EQ.'V'   .OR. CDPAR.EQ.'T' ) THEN
          DO JLEVP = 1, IMXCNT
            DO JL    = 1, MLNSET(KSET)
              ZLNPRESO(JL,JLEVP) = LOG(PRESO(JL,JLEVP))
            ENDDO
          ENDDO
        ENDIF

!*    2.  U COMPONENT

        IF(CDPAR.EQ.'U')     THEN
          CALL PPUV(NMXLEN,1,MLNSET(KSET),NFLEVG,IMXCNT,1,ILEVB,LLBELO,
     &     LLBLOW,ZLNPRESO,
     &     PXP5,PXPD5,PUF5,PVF5,
     &     PUPP,PVPP)

!*    3.  V COMPONENT

!*    4.  TEMPERATURE

        ELSEIF(CDPAR.EQ.'T')     THEN
          ZQI(:,:)=0.0
          ZQL(:,:)=0.0
          CALL GPRCP(NMXLEN,1,MLNSET(KSET),NFLEVG,
     &     PQF5(1,1),ZQI,ZQL,
     &     ZCP05,ZR05,ZKAP05)
          LLEXTR = .TRUE.
          CALL PPT(NMXLEN,1,MLNSET(KSET),NFLEVG,IMXCNT,1,ILEVB,
     &     PRESO,ZLNPRESO,LLBELO,LLBELS,LLBLOW,LLBLES,LLEXTR,POROG,
     &     PXP5,PXPD5,PTSTAR5,PT05,ZR05,PTF5,
     &     PTPP)

!*    5.  HUMIDITY
!*    5.1 REL. HUMIDITY

        ELSEIF(CDPAR.EQ.'H')     THEN
          ZRHMAX=1.2
          ZRHMIN=-0.2
          CALL PPRH(NMXLEN,1,MLNSET(KSET),NFLEVG,IMXCNT,1,ILEVB,
     &     PRESO,LLBELO,LLBLOW,ZRHMAX,ZRHMIN,
     &     PXP5,PXPD5,PQF5,PTF5,
     &     PHPP)

!*    5.2 Q

        ELSEIF(CDPAR.EQ.'Q')     THEN
          CALL PPQ(NMXLEN,1,MLNSET(KSET),NFLEVG,IMXCNT,1,ILEVB,
     &     PRESO,LLBELO,LLBLOW,
     &     PXP5,PXPD5,PQF5,
     &     PQPP)

!*    5.3 HUMIDITY, PWC. GIVES PWC FROM P=PRESO TO P=0.

        ELSEIF(CDPAR.EQ.'PWC')     THEN
          CALL PPPWC(NMXLEN,1,MLNSET(KSET),NFLEVG,IMXCNT,1,ILEVB,
     &     PRESO,ZLNPRESO,LLBELS,LLBLES,
     &     PXP5,PXPD5,PQF5,
     &     PHPP)

!*    6.  GEOPOTENTIAL

        ELSEIF(CDPAR.EQ.'Z')     THEN
          ZQI(:,:)=0.
          ZQL(:,:)=0.
          CALL GPRCP(NMXLEN,1,MLNSET(KSET),NFLEVG,
     &     PQF5(1,1),ZQI,ZQL,
     &     ZCP05,ZR05,ZKAP05)
          LLEXTR = .TRUE.
          CALL PPGEOP(NMXLEN,1,MLNSET(KSET),NFLEVG,IMXCNT,1,ILEVB,
     &     PRESO,ZLNPRESO,LLBELO,LLBELS,LLBLOW,LLBLES,LLEXTR,POROG,
     &     PXP5,PXPD5,PTSTAR5,PT05,ZR05,PLNPR5,PALPH5,PTF5,
     &     PZPP)

!*    7.  UNKNOWN PARAMETER

        ELSE
          WRITE(NULOUT,'('' *** ERROR IN PPOBSA'')')
          WRITE(NULOUT,'('' *** REQUESTED PARAMETER='',A)') CDPAR
          CALL ENDRUN
        ENDIF
!*    ------------------------------------------------------------------
      ENDIF
      RETURN
      END SUBROUTINE PPOBSA
