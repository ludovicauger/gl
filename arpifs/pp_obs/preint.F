      SUBROUTINE PREINT(KDLEN,KSET,
     &                  POROG,
     &                  PRESH5,PRESF5,PGEOPH5,PGEOPF5,
     &                  PXP5,PXPD5,PXZ5,PXZD5,PCP5,PRF5,PKAP5,
     &                  PUF5,PVF5,PTF5,PQF5,PO3F5,
     &                  PTSTAR5,PT05,
     &                  PDELP5,PRDELP5,PLNPR5,PALPH5,PRTGR5,
     &                  PRPRE5,PRPP5)

!****  PREINT  - PREPARATION OF THE VERTICAL INTERPOLATION

!     D. VASILJEVIC           02/01/91       ECMWF

!     PURPOSE
!     -------

!        PREINT PREPARES INTERPOLATION FOR ONE SET OF OBSERVATIONS.

!**   INTERFACE
!     ---------

!        CALL PREINT(KDLEN,..)

!        WHERE KDLEN   = FIRST DIMENSION
!              KSET    = NUMBER (NUMERO) OF THE OBS SET TO BE TREATED
!              POROG   = OROGRAPHY AT OBS. PONTS
!              PRESH5  = HALF LEVEL PRESS. AT OBS. POINTS
!              PRESF5  = FULL LEVEL PRESS. AT OBS. POINTS
!              PGEOPH5 = HALF LEVEL GEOP. AT OBS. POINTS
!              PGEOPF5 = FULL LEVEL GEOP. AT OBS. POINTS
!              PXP5    = INTERMEDIATE ARRAY (FOR INTERPOLATION IN P)
!              PXPD5   = ...........................................
!              PXZ5    = INTERMEDIATE ARRAY (FOR INTERPOLATION IN Z)
!              PXZD5   = ...........................................
!              PCP5    = Cp
!              PRF5    = R
!              PKAP5   =
!              PUF5    = U VALUES (MODEL) AT OB. POINS
!              PVF5    = V VALUES (MODEL) AT OB. POINS
!              PTF5    = T VALUES (MODEL) AT OB. POINS
!              PQF5    = Q VALUES (MODEL) AT OB. POINS
!              PO3F5   = O3 VALUES (MODEL) AT OB. POINS
!              PTSTAR5 = T*
!              PT05    = T0
!              PDELP5  = PRESSURE DIFF. ACROSS LAYERS
!              PRDELP5 = INVERSE OF THE ABOVE
!              PLNPR5  = LOG. OF THE RATIO OF PRESSURE
!              PALPH5  = COEFFICIENTS OF THE HYDROSTATICS
!              PRTGR5  = FOR PRESS. GRAD. TERM AND ENE. CONV.
!              PRPRE5  = INVERSE OF PRESSURE
!              PRPP5   = INVERSE OF P(j)*P(j+1)

!        PREINT IS CALLED FROM UPPERAIR AND SATEM

!**   METHOD
!     ------


!**   EXTERNALS
!     ---------

!        GPPREH - COMPUTES HALF LEVEL PRESSURES
!        GPPREF - COMPUTES FULL LEVEL PRESSURES
!        PPINIT - SET-UP AUX. ARRAYS FOR VERTICAL INTERPOLATION
!        GPXYB  - COMPUTES AUXILLARY ARRAYS
!        CTSTAR - COMPUTES STANDARD SURFACE TEMPERATURE AND SURFACE
!                 TEMPERATURE
!        GPRCP  -
!        GPGEO  -
!        PPINITZ- SET-UP AUX. ARRAYS FOR VERTICAL INTERPOLATION

!**   MODIFICATIONS
!     -------------
!     E.Andersson 92-06-22 : Introduce SATEM
!     E.Andersson 96-02-07 : Introduce SCATT
!     L. Isaksen  96-02-20 : NFLEV --> NFLEVG
!     M. Fisher   96-05-16 : Fill from GOMU5, etc. if in tangent linear
!     E.Andersson 97-11-14 : GOM-variables more flexible

!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEVG   ,NPPM     
      USE YOMSTA   , ONLY : NLEXTRAP
      USE YOMGEM   , ONLY : VBH      ,VAH      ,VC       ,VDELB
      USE YOMDYN   , ONLY : NLOSP
      USE YOMMVO   , ONLY :
     &            GOMU     ,GOMV     ,GOMT     ,GOMQ     ,GOMO3    ,
     &            GOMU5    ,GOMV5    ,GOMT5    ,GOMQ5    ,GOMO35   ,
     &            GOSP     ,GOSP5    ,
     &            GSMU     ,GSMV     ,GSMT     ,GSMQ     ,GSMO3    ,
     &            GSMU5    ,GSMV5    ,GSMT5    ,GSMQ5    ,GSMO35   ,
     &            GSSP     ,GSSUL    ,GSSVL    ,
     &            GSSP5    ,GSSUL5   ,GSSVL5   ,
     &            GSCU     ,GSCV     ,GSCT     ,GSCQ     ,GSCPS    ,
     &            GSCU5    ,GSCV5    ,GSCT5    ,GSCQ5    ,GSCPS5   ,
     &            LGOMU    ,LGOMV    ,LGOMT    ,LGOMQ    ,LGOMO3   ,
     &            LGSMU    ,LGSMV    ,LGSMT    ,LGSMQ    ,LGSMO3
      USE YOMOBA   , ONLY : MAPOMM
      USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,MABNOB
      USE YOMCTOBS , ONLY : ECOROG
      USE YOMCOCTP , ONLY : NSATEM   ,NSCATT
      USE YOMVRTL  , ONLY : LTLINT   ,LOBSTL
      

      IMPLICIT NONE
      INTEGER, INTENT(IN) :: KSET,KDLEN
      REAL
     & PRESH5   (KDLEN,0:NFLEVG     ),PRESF5  (KDLEN,  NFLEVG     )
     & ,PGEOPH5 (KDLEN,0:NFLEVG     ),PGEOPF5 (KDLEN,  NFLEVG     )
     & ,PXP5    (KDLEN,0:NFLEVG,NPPM),PXPD5   (KDLEN,0:NFLEVG,NPPM)
     & ,PXZ5    (KDLEN,0:NFLEVG,NPPM),PXZD5   (KDLEN,0:NFLEVG,NPPM)
     & ,PCP5    (KDLEN,  NFLEVG     ),PRF5    (KDLEN,  NFLEVG     )
     & ,PKAP5   (KDLEN,  NFLEVG     )
     & ,PALPH5  (KDLEN,  NFLEVG     ),PLNPR5  (KDLEN,  NFLEVG     )
     & ,PDELP5  (KDLEN,  NFLEVG     ),PRDELP5 (KDLEN,  NFLEVG     )
     & ,PRTGR5  (KDLEN,  NFLEVG     )
     & ,PRPRE5  (KDLEN,  NFLEVG     ),PRPP5   (KDLEN,  NFLEVG     )
     & ,PUF5    (KDLEN,0:NFLEVG     ),PVF5    (KDLEN,0:NFLEVG     )
     & ,PTF5    (KDLEN,0:NFLEVG     ),PQF5    (KDLEN,0:NFLEVG     )
     & ,PO3F5   (KDLEN,0:NFLEVG     )
     & ,POROG   (KDLEN              ),PTSTAR5 (KDLEN              )
     & ,PT05    (KDLEN              )

      REAL ZQI(KDLEN,  NFLEVG     ),ZQL(KDLEN,  NFLEVG     )
      INTEGER ISET,ILEN,IOBSTYPE,IABNOB,IPOSM
     &       ,JOBS,JLEV

!     ------------------------------------------------------------------
!*
!*
!        1.       PREPARATION OF INTERPOLATION
!                 ----------------------------

      ISET=ABS(KSET)
      ILEN     = MLNSET(ISET)
      IOBSTYPE = MOD(MTYPOB(ISET),100)

!   KSET < 0 INDICATES THAT MODEL DATA HAVE ALREADY BEEN FILLED
      IF(KSET.LT.0) GOTO 120

!*          1.1   FIND OUT RELEVANT ARRAYS FOR EACH OBSERVATION

      DO JOBS = 1,ILEN
        IABNOB = MABNOB(JOBS,ISET)
        IPOSM  = MAPOMM(IABNOB)

!*          1.1.1 SET OROGRAPHY

        POROG(JOBS) = ECOROG(IABNOB)

!*          1.1.2 SURFACE PRESSURE

        IF(IOBSTYPE.EQ.NSATEM) THEN
          IF (LTLINT.AND.LOBSTL) THEN
            PRESH5(JOBS,NFLEVG) = GSSP5(IPOSM)
          ELSE
            PRESH5(JOBS,NFLEVG) = GSSP(IPOSM)
          ENDIF
        ELSEIF(IOBSTYPE.EQ.NSCATT) THEN
          IF (LTLINT.AND.LOBSTL) THEN
            PRESH5(JOBS,NFLEVG) = GSCPS5(IPOSM)
          ELSE
            PRESH5(JOBS,NFLEVG) = GSCPS(IPOSM)
          ENDIF
        ELSE
          IF (LTLINT.AND.LOBSTL) THEN
            PRESH5(JOBS,NFLEVG) = GOSP5(IPOSM)
          ELSE
            PRESH5(JOBS,NFLEVG) = GOSP(IPOSM)
          ENDIF
        ENDIF

        IF(NLOSP.NE.1) THEN
          PRESH5(JOBS,NFLEVG) = EXP(PRESH5(JOBS,NFLEVG))
        ENDIF
      ENDDO

!*          1.1.3 FILL OUT THE AD HOC ARRAYS WITH THE MODEL VALUES FOR
!                 U, V, T AND Q

      DO JOBS = 1,ILEN
        IABNOB = MABNOB(JOBS,ISET)
        IPOSM  = MAPOMM(IABNOB)

        IF(IOBSTYPE.EQ.NSATEM) THEN
          DO JLEV = 1,NFLEVG
            IF (LTLINT.AND.LOBSTL) THEN
              IF(LGSMU) PUF5(JOBS,JLEV) = GSMU5(JLEV,IPOSM)
              IF(LGSMV) PVF5(JOBS,JLEV) = GSMV5(JLEV,IPOSM)
              IF(LGSMT) PTF5(JOBS,JLEV) = GSMT5(JLEV,IPOSM)
              IF(LGSMQ) PQF5(JOBS,JLEV) = GSMQ5(JLEV,IPOSM)
              IF(LGSMO3) PO3F5(JOBS,JLEV) = GSMO35(JLEV,IPOSM)
              IF(.NOT.LGSMU) PUF5(JOBS,JLEV) = GSSUL5(IPOSM)
              IF(.NOT.LGSMV) PVF5(JOBS,JLEV) = GSSVL5(IPOSM)
            ELSE
              IF(LGSMU) PUF5(JOBS,JLEV) = GSMU(JLEV,IPOSM)
              IF(LGSMV) PVF5(JOBS,JLEV) = GSMV(JLEV,IPOSM)
              IF(LGSMT) PTF5(JOBS,JLEV) = GSMT(JLEV,IPOSM)
              IF(LGSMQ) PQF5(JOBS,JLEV) = GSMQ(JLEV,IPOSM)
              IF(LGSMO3) PO3F5(JOBS,JLEV) = GSMO3(JLEV,IPOSM)
              IF(.NOT.LGSMU) PUF5(JOBS,JLEV) = GSSUL(IPOSM)
              IF(.NOT.LGSMV) PVF5(JOBS,JLEV) = GSSVL(IPOSM)
            ENDIF
          ENDDO
        ELSEIF(IOBSTYPE.EQ.NSCATT) THEN
          DO JLEV = 1,NFLEVG
            IF (LTLINT.AND.LOBSTL) THEN
              PUF5(JOBS,JLEV) = GSCU5(IPOSM)
              PVF5(JOBS,JLEV) = GSCV5(IPOSM)
              PTF5(JOBS,JLEV) = GSCT5(IPOSM)
              PQF5(JOBS,JLEV) = GSCQ5(IPOSM)
            ELSE
              PUF5(JOBS,JLEV) = GSCU(IPOSM)
              PVF5(JOBS,JLEV) = GSCV(IPOSM)
              PTF5(JOBS,JLEV) = GSCT(IPOSM)
              PQF5(JOBS,JLEV) = GSCQ(IPOSM)
            ENDIF
          ENDDO
        ELSE
          DO JLEV = 1,NFLEVG
            IF (LTLINT.AND.LOBSTL) THEN
              IF(LGOMU) PUF5(JOBS,JLEV) = GOMU5(JLEV,IPOSM)
              IF(LGOMV) PVF5(JOBS,JLEV) = GOMV5(JLEV,IPOSM)
              IF(LGOMT) PTF5(JOBS,JLEV) = GOMT5(JLEV,IPOSM)
              IF(LGOMQ) PQF5(JOBS,JLEV) = GOMQ5(JLEV,IPOSM)
              IF(LGOMO3) PO3F5(JOBS,JLEV) = GOMO35(JLEV,IPOSM)
            ELSE
              IF(LGOMU) PUF5(JOBS,JLEV) = GOMU(JLEV,IPOSM)
              IF(LGOMV) PVF5(JOBS,JLEV) = GOMV(JLEV,IPOSM)
              IF(LGOMT) PTF5(JOBS,JLEV) = GOMT(JLEV,IPOSM)
              IF(LGOMQ) PQF5(JOBS,JLEV) = GOMQ(JLEV,IPOSM)
              IF(LGOMO3) PO3F5(JOBS,JLEV) = GOMO3(JLEV,IPOSM)
            ENDIF
          ENDDO
        ENDIF
      ENDDO

!*          1.2   COMPUTATION OF HALF LEVEL PRESSURES
  120 CONTINUE
      CALL GPPREH(KDLEN,1,ILEN,NFLEVG,VAH,VBH,PRESH5)

!*          1.3   SOME OTHER PREPARATIONS FOR INTERPOLATION

      CALL GPXYB(KDLEN,1,ILEN,NFLEVG,
     &           VDELB,VC,
     &           PRESH5,
     &           PDELP5,PRDELP5,PLNPR5,PALPH5,PRTGR5,
     &           PRPRE5,PRPP5)

!*          1.4   COMPUTATION OF HALF AND FULL LEVEL PRESSURES

      CALL GPPREF(KDLEN,1,ILEN,NFLEVG,VAH,VBH
     &          ,PALPH5,PRESH5,PRESF5)

!*          1.5   COMPUTION OF THE GEOPOTENTIALS ON THE MODEL LEVELS

!*          1.5.1  PRELIMINARY COMPUTATION

      ZQI(:,:)=0.
      ZQL(:,:)=0.
      CALL GPRCP(KDLEN,1,ILEN,NFLEVG,
     &           PQF5(1,1),ZQI,ZQL,
     &           PCP5,PRF5,PKAP5)

!*          1.5.2  GEOP. CALCULATION

      DO JOBS=1,ILEN
        DO JLEV=0,NFLEVG-1
          PGEOPH5(JOBS,JLEV )=0.
        ENDDO
        PGEOPH5(JOBS,NFLEVG)=POROG(JOBS)
      ENDDO
      CALL GPGEO(KDLEN,1,ILEN,NFLEVG,
     &           PGEOPH5,PGEOPF5,
     &           PTF5(1,1),PRF5,PLNPR5,PALPH5)

!*          1.6   COMPUTION OF AUX. ARRAYS FOR VERTICAL INTERPOLATIONS

!*          1.6.1 VERTICAL INTERPOLATIONS IN P

      CALL PPINIT (KDLEN,1,ILEN,NFLEVG,
     &             PRESH5,PRESF5,
     &             PXP5,PXPD5)

!*          1.6.2 VERTICAL INTERPOLATIONS IN Z

      CALL PPINITZ(KDLEN,1,ILEN,NFLEVG,
     &             PGEOPH5,PGEOPF5,
     &             PXZ5,PXZD5)

!*          1.7   COMPUTE T* AND T0

      CALL CTSTAR(KDLEN,1,ILEN,
     &            PTF5(1,NLEXTRAP),PRESH5(1,NFLEVG),PRESF5(1,NLEXTRAP),
     &            POROG,
     &            PTSTAR5,PT05)
!*
!     ------------------------------------------------------------------

!        2.       RETURN
!                 ------

      RETURN
      END SUBROUTINE PREINT
