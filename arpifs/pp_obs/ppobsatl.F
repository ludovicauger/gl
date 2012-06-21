      SUBROUTINE PPOBSATL (CDPAR,KSET,KCOUNT,PRESO,
     &                     POROG,
     &                     PRESH,PRESF,PXP,PXPD,PUF,PVF,PTF,PQF,
     &                     PTSTAR,PT0,PLNPR,PALPH,
     &                     PUPP,PVPP,PTPP,PHPP,PQPP,PZPP,
     &                     PRESH5,PRESF5,PXP5,PXPD5,PUF5,PVF5,PTF5,PQF5,
     &                     PTSTAR5,PT05,PLNPR5,PALPH5)

!**** PPOBSA - POST-PROCESSING

!     D. VASILJEVIC          ECMWF           91-01-03
!     (TANGENT LINEAR VERSION - MIKE FISHER ECMWF)

!     PURPOSE
!     -------

!        FIND OUT AN EQUIVALENT MODEL PARAMETER FOR A GIVEN OBSERVED.

!**   INTERFACE
!     ---------

!        CALL PPOBSATL (CDPAR,KSET,KCOUNT,PRESO,
!    C                  POROG,
!    I                  PRESH,PRESF,PXP,PXPD,PUF,PVF,PTF,PQF,
!    I                  PTSTAR,PT0,PLNPR,PALPH,
!    O                  PUPP,PVPP,PHPP,PZPP)
!    R                  PRESH5,PRESF5,PXP5,PXPD5,PUF5,PVF5,PTF5,PQF5,
!    R                  PTSTAR5,PT05,PLNPR5,PALPH5)

!     WHERE CDPAR    : PARAMETER FOR POST-PROCESSING
!           KSET    : OBS. SET NUMBER
!           KCOUNT  : COUNTER FOR THE PARTICULAR OBS. PARAMETER
!           PRESO   : OBSERVED PRESSURES
!           POROG   : OROGRAPHY
!           PRESH   : INCREMENT HALF LEVEL PRESSURES
!           PRESF   : INCREMENT FULL LEVEL PRESSURES
!           PXP     : INCREMENT INTERMEDIATE ARRAY
!           PXPD    : ..................
!           PUF     : INCREMENT U AT MODEL FULL LEVELS
!           PVF     : INCREMENT V AT MODEL FULL LEVELS
!           PTF     : INCREMENT T AT MODEL FULL LEVELS
!           PQF     : INCREMENT Q AT MODEL FULL LEVELS
!           PTSTAR  : INCREMENT T*
!           PT0     : INCREMENT T0
!           PLNPR   : INCREMENT LOG. OF THE RATIO OF PRESSURE
!           PALPH   : INCREMENT COEFFICIENTS OF THE HYDROSTATICS
!           PRESH5  : FIRST GUESS HALF LEVEL PRESSURES
!           PRESF5  : FIRST GUESS FULL LEVEL PRESSURES
!           PXP5    : INTERMEDIATE ARRAY
!           PXPD5   : ..................
!           PUF5    : FIRST GUESS U AT MODEL FULL LEVELS
!           PVF5    : FIRST GUESS V AT MODEL FULL LEVELS
!           PTF5    : FIRST GUESS T AT MODEL FULL LEVELS
!           PQF5    : FIRST GUESS Q AT MODEL FULL LEVELS
!           PTSTAR5 : FIRST GUESS T*
!           PT05    : FIRST GUESS T0
!           PLNPR5  : FIRST GUESS LOG. OF THE RATIO OF PRESSURE
!           PALPH5  : FIRST GUESS COEFFICIENTS OF THE HYDROSTATICS
!           PUPP    : U (POST-PROCESSED)
!           PVPP    : V        "
!           PTPP    : T        "
!           PHPP    : RH/PWC   "
!           PQPP    : Q        "
!           PZPP    : Z        "

!        PPOBSATL IS CALLED FROM SURFACEO AND UPPERAIR.
!     PILOT.

!**   METHOD
!     ------

!        CALL TO AN APPROPIRIATE POST-PROCESSING ROUTINE

!**   EXTERNALS
!     ---------

!        PPFLEV   - FIND PRESSURE LEVEL UNDER SPECIFIED PRESSURES
!        PPUVTL   - U,V POST-PROCESSING
!        PPTTL    - T         "
!        PPRHTL   - RH        "
!        PPRQTL   - Q         "
!        PPPWCTL  - PWC       "
!        PPGEOPTL - Z         "
!        GPRCPTL  - COMPUTE R, CP AND KAPPA

!**   MODIFICATIONS
!     -------------
!     EA920622 - Introduce PWC
!     EA960207 - Remove 'V'-option
!     FV970427 - Call to PPRHTL corrected
!     FV971113 - Correct PXPD,PXPD5 dimensions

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
     & PRESH5  (NMXLEN,0:NFLEVG  ),PRESF5  (NMXLEN,  NFLEVG  )
     & ,PXP5    (NMXLEN,0:NFLEVG,NPPM),PXPD5   (NMXLEN,0:NFLEVG,NPPM)
     & ,PUF5    (NMXLEN,0:NFLEVG  ),PVF5    (NMXLEN,0:NFLEVG  )
     & ,PTF5    (NMXLEN,0:NFLEVG  ),PQF5    (NMXLEN,0:NFLEVG  )
     & ,PUPP    (NMXLEN,  NMXNVO  ),PVPP    (NMXLEN,  NMXNVO  )
     & ,PTPP    (NMXLEN,  NMXNVO  ),PHPP    (NMXLEN,  NMXNVO  )
     & ,PQPP    (NMXLEN,  NMXNVO  ),PZPP    (NMXLEN,  NMXNVO  )
     & ,POROG   (NMXLEN           )
     & ,PTSTAR5 (NMXLEN           ),PT05    (NMXLEN           )
     & ,PLNPR5  (NMXLEN,  NFLEVG  ),PALPH5  (NMXLEN,  NFLEVG  )
      REAL
     & PRESO   (NMXLEN,NMXNVO    ),ZLNPRESO(NMXLEN,NMXNVO    )
     & ,PRESH   (NMXLEN,0:NFLEVG  ),PRESF   (NMXLEN,  NFLEVG  )
     & ,PXP     (NMXLEN,0:NFLEVG,NPPM),PXPD    (NMXLEN,0:NFLEVG,NPPM)
     & ,PUF     (NMXLEN,  NFLEVG  ),PVF     (NMXLEN,  NFLEVG  )
     & ,PTF     (NMXLEN,  NFLEVG  ),PQF     (NMXLEN,  NFLEVG  )
     & ,PTSTAR  (NMXLEN           ),PT0     (NMXLEN           )
     & ,PLNPR   (NMXLEN,  NFLEVG  ),PALPH   (NMXLEN,  NFLEVG  )
     & ,ZUF     (NMXLEN,0:NFLEVG  ),ZVF     (NMXLEN,0:NFLEVG  )
     & ,ZTF     (NMXLEN,0:NFLEVG  ),ZQF     (NMXLEN,0:NFLEVG  )
      INTEGER
     & KCOUNT(NMXLEN),ILEVB (NMXLEN,NMXNVO,NPPM)
      LOGICAL
     & LLBELO(NMXLEN,NMXNVO),LLBELS(NMXLEN,NMXNVO)
     & ,LLBLOW(NMXNVO)       ,LLBLES(NMXNVO)

      REAL ZR0(NMXLEN,NFLEVG),ZCP0(NMXLEN,NFLEVG),ZKAP0(NMXLEN,NFLEVG)
      REAL ZR05(NMXLEN,NFLEVG),ZCP05(NMXLEN,NFLEVG)
      REAL ZKAP05(NMXLEN,NFLEVG)
      REAL ZQI(NMXLEN,NFLEVG),ZQL(NMXLEN,NFLEVG)
      REAL ZQI5(NMXLEN,NFLEVG),ZQL5(NMXLEN,NFLEVG)
!*
!     ------------------------------------------------------------------

!        1.       POST-PROCESSING
!                 ---------------

!*          1.1   PREPARATION

!*          1.1.1 MAX. NO. OF LEVELS

      IMXCNT = MAXVAL(KCOUNT(1:MLNSET(KSET)))
      IF(IMXCNT.EQ.0) GOTO 2

!*          1.1.2 FIND OUT PRESSURE LEVEL BELOW SPECIFIED (OBSERVED)
!                 PRESSURES

      CALL PPFLEV(NMXLEN,1,MLNSET(KSET),NFLEVG,IMXCNT,
     &            PRESO,PRESH5,PRESF5,
     &            ILEVB,
     &            LLBELO,LLBELS,LLBLOW,LLBLES)

!*          1.1.3 COPY PUF, ETC. TO OVERDIMENSIONED ARRAYS

      DO JOBS=1,NMXLEN
        ZUF(JOBS,0)=0.
        ZVF(JOBS,0)=0.
        ZTF(JOBS,0)=0.
        ZQF(JOBS,0)=0.
      ENDDO

      DO JLEV=1,NFLEVG
        DO JOBS=1,NMXLEN
          ZUF(JOBS,JLEV)=PUF(JOBS,JLEV)
          ZVF(JOBS,JLEV)=PVF(JOBS,JLEV)
          ZTF(JOBS,JLEV)=PTF(JOBS,JLEV)
          ZQF(JOBS,JLEV)=PQF(JOBS,JLEV)
        ENDDO
      ENDDO

!*          1.1.4 LN(P)

      IF(CDPAR.EQ.'Z' .OR. CDPAR.EQ.'PWC' .OR.
     &   CDPAR.EQ.'U' .OR. CDPAR.EQ.'V'   .OR.
     &   CDPAR.EQ.'T'     ) THEN
        DO JLEVP=1,IMXCNT
          DO JL   =1,MLNSET(KSET)
            ZLNPRESO(JL,JLEVP)=LOG(PRESO(JL,JLEVP))
          ENDDO
        ENDDO
      ENDIF

!*          1.2   U AND V COMPONENTS

      IF(CDPAR.EQ.'U') THEN
        CALL PPUVTL (NMXLEN,1,MLNSET(KSET),NFLEVG,IMXCNT,1,ILEVB,LLBELO,
     &               LLBLOW,ZLNPRESO,
     &               PXP,PXPD,ZUF,ZVF,
     &               PUPP,PVPP,
     &               PXP5,PXPD5,PUF5,PVF5)

!*          1.4   TEMPERATURE

      ELSEIF(CDPAR.EQ.'T') THEN
        CALL GPRCP(NMXLEN,1,MLNSET(KSET),NFLEVG,
     &             PQF5(1,1),ZQI5,ZQL5,ZCP05,ZR05,ZKAP05)
        CALL GPRCPTL (NMXLEN,1,MLNSET(KSET),NFLEVG,
     &                PQF (1,1),ZQI, ZQL, ZCP0 ,ZR0,
     &                ZKAP0 ,ZCP05, ZR05)
        LLEXTR = .TRUE.
        CALL PPTTL (NMXLEN,1,MLNSET(KSET),NFLEVG,IMXCNT,1,ILEVB,
     &        PRESO,ZLNPRESO,LLBELO,LLBELS,LLBLOW,LLBLES,LLEXTR,POROG,
     &               PXP,PXPD,PTSTAR,PT0,ZR0,ZTF,PTPP,
     &               PXP5,PXPD5,PTSTAR5,PT05,ZR05,PTF5)

!*          1.5   HUMIDITY

!*          1.5.1 REL. HUMIDITY

      ELSEIF(CDPAR.EQ.'H') THEN
        ZRHMAX=1.2
        ZRHMIN=-0.2
        CALL PPRHTL (NMXLEN,1,MLNSET(KSET),NFLEVG,IMXCNT,1,ILEVB,
     &               PRESO,LLBELO,LLBLOW,ZRHMAX,ZRHMIN,
     &               PXP,PXPD,ZQF,ZTF,
     &               PHPP,
     &               PXP5,PXPD5,PTF5,PQF5)

!*          1.5.2 Q

      ELSEIF(CDPAR.EQ.'Q') THEN
        CALL PPQTL (NMXLEN,1,MLNSET(KSET),NFLEVG,IMXCNT,1,ILEVB,
     &              PRESO,LLBELO,LLBLOW,
     &              PXP,PXPD,ZQF,
     &              PQPP,
     &              PXP5,PXPD5,PQF5)

!*          1.5.3 HUMIDITY, PWC. GIVES PWC FROM P=PRESO TO P=0.

      ELSEIF(CDPAR.EQ.'PWC') THEN
        CALL PPPWCTL (NMXLEN,1,MLNSET(KSET),NFLEVG,IMXCNT,1,ILEVB,
     &                PRESO,ZLNPRESO,LLBELS,LLBLES,
     &                PXP,PXPD,ZQF,
     &                PHPP,
     &                PXP5,PXPD5,PQF5)

!*          1.6   GEOPOTENTIAL

      ELSEIF(CDPAR.EQ.'Z') THEN

!*          1.6.2 POST-PROCESSING OF GEOPOTENTIAL

        ZQI5(:,:)=0.0
        ZQL5(:,:)=0.0
        CALL GPRCP(NMXLEN,1,MLNSET(KSET),NFLEVG,
     &             PQF5(1,1),ZQI5,ZQL5,ZCP05,ZR05,ZKAP05)
        CALL GPRCPTL (NMXLEN,1,MLNSET(KSET),NFLEVG,
     &                PQF (1,1),ZQI, ZQL, ZCP0 ,ZR0,
     &                ZKAP0 ,ZCP05, ZR05)
        LLEXTR = .TRUE.
        CALL PPGEOPTL (NMXLEN,1,MLNSET(KSET),NFLEVG,IMXCNT,1,ILEVB,
     &    PRESO,ZLNPRESO,LLBELO,LLBELS,LLBLOW,LLBLES,LLEXTR,POROG,
     &              PXP,PXPD,PTSTAR,PT0,ZR0,PLNPR,PALPH,ZTF,
     &              PZPP,
     &              PXP5,PXPD5,PTSTAR5,PT05,ZR05,PLNPR5,PALPH5,PTF5)

!*          1.7   UNKNOWN PARAETER

      ELSE
        WRITE(NULOUT,'('' *** ERROR IN PPOBSATL'')')
        WRITE(NULOUT,'('' *** REQUESTED PARAMETER='',A)') CDPAR
        CALL ENDRUN
      ENDIF
!*
!     ------------------------------------------------------------------

!        2.       RETURN
!                 ------

 2    CONTINUE
      RETURN
      END SUBROUTINE PPOBSATL
