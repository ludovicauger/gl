      SUBROUTINE PREINTAD(KDLEN,KSET,
     &                    POROG,
     &                    PRESH,PRESF,PGEOPH,PGEOPF,
     &                    PXP,PXPD,PXZ,PXZD,PCP,PRF,PKAP,
     &                    PUF,PVF,PTF,PQF,PO3F,
     &                    PTSTAR,PT0,
     &                    PDELP,PRDELP,PLNPR,PALPH,PRTGR,
     &                    PRPRE,PRPP,
     &                    PRESH5,PRESF5,PGEOPH5,PGEOPF5,
     &                    PXP5,PXPD5,PXZ5,PXZD5,PCP5,PRF5,PKAP5,
     &                    PUF5,PVF5,PTF5,PQF5,PO3F5,
     &                    PTSTAR5,PT05,
     &                    PDELP5,PRDELP5,PLNPR5,PALPH5,PRTGR5,
     &                    PRPRE5,PRPP5)

!****  PREINTAD  - ADJOINT OF PREPARATION OF THE VERTICAL INTERPOLATION

!     D. VASILJEVIC           02/01/91       ECMWF

!     PURPOSE
!     -------

!        ADJOINT CALCULATION OF INTERPOLATION PREPARATION.

!**   INTERFACE
!     ---------

!        CALL PREINTAD(KDLEN,KSET,
!    1                 POROG,
!    2                 PRESH,PRESF,PGEOPH,PGEOPF,
!    3                 PXP,PXPD,PXZ,PXZD,PCP,PRF,PKAP,
!    4                 PUF,PVF,PTF,PQF,PO3F,
!    5                 PTSTAR,PT0,
!    6                 PDELP,PRDELP,PLNPR,PALPH,PRTGR,
!    7                 PRPRE,PRPP,
!    1                 PRESH5,PRESF5,PGEOPH5,PGEOPF5,
!    2                 PXP5,PXPD5,PXZ5,PXZD5,PCP5,PRF5,PKAP5,
!    3                 PUF5,PVF5,PTF5,PQF5,PO3F5,
!    4                 PTSTAR5,PT05,
!    5                 PDELP5,PRDELP5,PLNPR5,PALPH5,PRTGR5,
!    6                 PRPRE5,PRPP5)
!      WHERE KDLEN   = FIRST DIMENSION
!            KSET    = NUMBER (NUMERO) OF THE OBS SET TO BE TREATED
!            POROG   = OROGRAPHY AT OBS. PONTS
!            PRESH   =  GRAD. WITH RESPECT TO PRESH5
!            PRESF   =  ..................... PRESF5
!            PGEOPH  =  ..................... PGEOPH5
!            PGEOPF  =  ..................... PGEOPF5
!            PXP     =  ..................... PXP5
!            PXPD    =  ..................... PXPD5
!            PXZ     =  ..................... PXZ5
!            PXZD    =  ..................... PXZD5
!            PCP     =  ..................... PCP5
!            PRF     =  ..................... PRF5
!            PKAP    =  ..................... PKAP5
!            PUF     =  ..................... PUF5
!            PVF     =  ..................... PVF5
!            PTF     =  ..................... PTF5
!            PQF     =  ..................... PQF5
!            PO3F    =  ..................... PO3F5
!            PTSTAR  =  ..................... PTSTAR5
!            PT0     =  ..................... PT05
!            PDELP   =  ..................... PDELP5
!            PRDELP  =  ..................... PRDELP5
!            PLNPR   =  ..................... PLNPR5
!            PALPH   =  ..................... PLAPH5
!            PRTGR   =  ..................... PRTGR5
!            PRPRE   =  ..................... PRTGR5
!            PRPP    =  ..................... PRPP5
!            PRESH5  = HALF LEVEL PRESS. AT OBS. POINTS
!            PRESF5  = FULL LEVEL PRESS. AT OBS. POINTS
!            PGEOPH5 = HALF LEVEL GEOP. AT OBS. POINTS
!            PGEOPF5 = FULL LEVEL GEOP. AT OBS. POINTS
!            PXP5    = INTERMMEDITE ARRAY
!            PXPD5   = ..................
!            PXZ5    = INTERMMEDITE ARRAY
!            PXZD5   = ..................
!            PCP5    = Cp
!            PRF5    = R
!            PKAP5   =
!            PUF5    = U VALUES (MODEL) AT OB. POINS
!            PVF5    = V VALUES (MODEL) AT OB. POINS
!            PTF5    = T VALUES (MODEL) AT OB. POINS
!            PQF5    = Q VALUES (MODEL) AT OB. POINS
!            PO3F5   = O3 VALUES (MODEL) AT OB. POINS
!            PTSTAR5 = T*
!            PT05    = T0
!            PDELP5  = PRESSURE DIFF. ACROSS LAYERS
!            PRDELP5 = INVERSE OF THE ABOVE
!            PLNPR5  = LOG. OF THE RATIO OF PRESSURE
!            PALPH5  = COEFFICIENTS OF THE HYDROSTATICS
!            PRTGR5  = FOR PRESS. GRAD. TERM AND ENE. CONV.
!            PRPRE5  = INVERSE OF PRESSURE
!            PRPP5   = INVERSE OF P(j)*P(j+1)

!        PREINTAD IS CALLED FROM UPPERAIR AND SATEM.

!**   METHOD
!     ------


!**   EXTERNALS
!     ---------

!        CTSTARAD - ADJOINT OF CTSTAR
!        PPINITZA - .......... PPINITZ
!        PPINITAD - .......... PPINIT
!        GPGEOAD  - .......... GPGEO
!        GPRCPAD  - .......... GPRCP
!        GPPREFAD - .......... GPPREF
!        GPXYBAD  - .......... GPXYB
!        GPPREHAD - .......... GPPREH

!**   MODIFICATIONS
!     -------------
!     E.Andersson 92-06-22 : Introduce SATEM
!     E.Andersson 96-02-07 : Introduce SCATT
!     L.Isaksen   96-02-20 : NFLEV --> NFLEVG
!     E.Andersson 96-07-08 : Fujitsu vectorisation
!     E.Andersson 97-11-14 : GOM-variables more flexible

!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEVG   ,NPPM     
      USE YOMSTA   , ONLY : NLEXTRAP
      USE YOMGEM   , ONLY : VBH      ,VAH      ,VC       ,VDELB
      USE YOMDYN   , ONLY : NLOSP
      USE YOMMVO   , ONLY :
     &            GOMU     ,GOMV     ,GOMT     ,GOMQ     ,GOMO3    ,
     &            GOSP     ,
     &            GSMU     ,GSMV     ,GSMT     ,GSMQ     ,GSMO3    ,
     &            GSSP     ,GSSUL    ,GSSVL    ,
     &            GSCU     ,GSCV     ,GSCT     ,GSCQ     ,GSCPS    ,
     &            LGOMU    ,LGOMV    ,LGOMT    ,LGOMQ    ,LGOMO3   ,
     &            LGSMU    ,LGSMV    ,LGSMT    ,LGSMQ    ,LGSMO3
      USE YOMOBA   , ONLY : MAPOMM
      USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,MABNOB
      USE YOMCOCTP , ONLY : NSATEM   ,NSCATT
      

      IMPLICIT NONE
      INTEGER, INTENT(IN) :: KSET,KDLEN
      REAL
     & PRESH5  (KDLEN,0:NFLEVG     ),PRESF5  (KDLEN,  NFLEVG     )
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
      REAL
     & PRESH   (KDLEN,0:NFLEVG     ),PRESF   (KDLEN,  NFLEVG     )
     & ,PGEOPH  (KDLEN,0:NFLEVG     ),PGEOPF  (KDLEN,  NFLEVG     )
     & ,PXP     (KDLEN,0:NFLEVG,NPPM),PXPD    (KDLEN,0:NFLEVG,NPPM)
     & ,PXZ     (KDLEN,0:NFLEVG,NPPM),PXZD    (KDLEN,0:NFLEVG,NPPM)
     & ,PCP     (KDLEN,  NFLEVG     ),PRF     (KDLEN,  NFLEVG     )
     & ,PKAP    (KDLEN,  NFLEVG     )
     & ,PALPH   (KDLEN,  NFLEVG     ),PLNPR   (KDLEN,  NFLEVG     )
     & ,PDELP   (KDLEN,  NFLEVG     ),PRDELP  (KDLEN,  NFLEVG     )
     & ,PRTGR   (KDLEN,  NFLEVG     )
     & ,PRPRE   (KDLEN,  NFLEVG     ),PRPP    (KDLEN,  NFLEVG     )
     & ,PUF     (KDLEN,  NFLEVG     ),PVF     (KDLEN,  NFLEVG     )
     & ,PTF     (KDLEN,  NFLEVG     ),PQF     (KDLEN,  NFLEVG     )
     & ,PO3F    (KDLEN,  NFLEVG     )
     & ,PTSTAR  (KDLEN              ),PT0     (KDLEN              )

      REAL ZQIF (KDLEN,  NFLEVG     ),ZQLF    (KDLEN,  NFLEVG     )
      INTEGER ILEN,IOBSTYPE,IABNOB,IPOSM
     &       ,JOBS,JLEV
      REAL ZPRES

!     ------------------------------------------------------------------
!*
!*
!        1.       ADJOINT OF INTERPOLATION PREPARATION
!                 ------------------------------------

      ILEN     = MLNSET(KSET)
      IOBSTYPE = MOD(MTYPOB(KSET),100)
      CALL CTSTARAD(KDLEN,1,ILEN,
     &              PTF(1,NLEXTRAP),PRESH(1,NFLEVG),PRESF(1,NLEXTRAP),
     &              POROG,
     &              PTSTAR,PT0,
     &              PTF5(1,NLEXTRAP),PRESH5(1,NFLEVG),
     &              PRESF5(1,NLEXTRAP))

      CALL PPINITZA(KDLEN,1,ILEN,NFLEVG,
     &              PGEOPH,PGEOPF,
     &              PXZ,PXZD,
     &              PGEOPH5,PGEOPF5,PXZ5)

      CALL PPINITAD(KDLEN,1,ILEN,NFLEVG,
     &              PRESH,PRESF,
     &              PXP,PXPD,
     &              PRESH5,PRESF5,PXP5)

      CALL GPGEOAD(KDLEN,1,ILEN,NFLEVG,
     &             PGEOPH,PGEOPF,
     &             PTF,PRF,PLNPR,PALPH,
     &             PTF5(1,1),PRF5,PLNPR5,PALPH5)

      CALL GPRCPAD(KDLEN,1,ILEN,NFLEVG,
     &             PQF,ZQIF,ZQLF,
     &             PCP,PRF,PKAP,
     &             PCP5,PRF5)

      CALL GPPREFAD(KDLEN,1,ILEN,NFLEVG,VAH,VBH
     &             ,PALPH,PRESH,PRESF
     &             ,PALPH5,PRESH5,PRESF5)

      CALL GPXYBAD(KDLEN,1,ILEN,NFLEVG,
     &             VDELB,VC,
     &             PRESH,
     &             PDELP,PRDELP,PLNPR,PALPH,PRTGR,
     &             PRPRE,PRPP,
     &             PRESH5,PDELP5,PRDELP5,PLNPR5,PRPRE5,PRPP5)

      CALL GPPREHAD(KDLEN,1,ILEN,NFLEVG,VAH,VBH,PRESH)

!*          6.1   STORE THE GRADIENT IN GOM. TABLES - UPPERAIR

      DO JOBS = 1,ILEN
        IABNOB = MABNOB(JOBS,KSET)
        IPOSM = MAPOMM(IABNOB)

        IF(IOBSTYPE.EQ.NSATEM) THEN
          DO JLEV = 1,NFLEVG
            IF(LGSMU) GSMU(JLEV,IPOSM)=GSMU(JLEV,IPOSM)+PUF(JOBS,JLEV)
            IF(LGSMV) GSMV(JLEV,IPOSM)=GSMV(JLEV,IPOSM)+PVF(JOBS,JLEV)
            IF(LGSMT) GSMT(JLEV,IPOSM)=GSMT(JLEV,IPOSM)+PTF(JOBS,JLEV)
            IF(LGSMQ) GSMQ(JLEV,IPOSM)=GSMQ(JLEV,IPOSM)+PQF(JOBS,JLEV)
            IF(LGSMO3) GSMO3(JLEV,IPOSM)=
     &                 GSMO3(JLEV,IPOSM)+PO3F(JOBS,JLEV)
          ENDDO
        ELSEIF(IOBSTYPE.EQ.NSCATT) THEN
          CONTINUE
        ELSE
          DO JLEV = 1,NFLEVG
            IF(LGOMU) GOMU(JLEV,IPOSM)=GOMU(JLEV,IPOSM)+PUF(JOBS,JLEV)
            IF(LGOMV) GOMV(JLEV,IPOSM)=GOMV(JLEV,IPOSM)+PVF(JOBS,JLEV)
            IF(LGOMT) GOMT(JLEV,IPOSM)=GOMT(JLEV,IPOSM)+PTF(JOBS,JLEV)
            IF(LGOMQ) GOMQ(JLEV,IPOSM)=GOMQ(JLEV,IPOSM)+PQF(JOBS,JLEV)
            IF(LGOMO3) GOMO3(JLEV,IPOSM)=
     &                 GOMO3(JLEV,IPOSM)+PO3F(JOBS,JLEV)
          ENDDO
        ENDIF

      ENDDO

!*          6.1.3 STORE THE GRADIENT WITH RESPECT TO SUR. VARIABLES

!OCL NOVREC
      DO JOBS = 1,ILEN
        IABNOB = MABNOB(JOBS,KSET)
        IPOSM = MAPOMM(IABNOB)

        IF(NLOSP.EQ.1)         THEN
          ZPRES=PRESH(JOBS,NFLEVG)
        ELSE
          ZPRES=PRESH5(JOBS,NFLEVG)*PRESH(JOBS,NFLEVG)
        ENDIF

        IF(IOBSTYPE.EQ.NSATEM) THEN
          GSSP(IPOSM) = GSSP(IPOSM)+ZPRES
          IF(.NOT.LGSMU) GSSUL(IPOSM)=GSSUL(IPOSM)+PUF(JOBS,NFLEVG)
          IF(.NOT.LGSMV) GSSVL(IPOSM)=GSSVL(IPOSM)+PVF(JOBS,NFLEVG)
        ELSEIF(IOBSTYPE.EQ.NSCATT) THEN
          GSCPS(IPOSM)= GSCPS(IPOSM)+ZPRES
          GSCU(IPOSM) = GSCU(IPOSM)+PUF(JOBS,NFLEVG)
          GSCV(IPOSM) = GSCV(IPOSM)+PVF(JOBS,NFLEVG)
          GSCT(IPOSM) = GSCT(IPOSM)+PTF(JOBS,NFLEVG)
          GSCQ(IPOSM) = GSCQ(IPOSM)+PQF(JOBS,NFLEVG)
        ELSE
          GOSP(IPOSM) = GOSP(IPOSM)+ZPRES
        ENDIF

      ENDDO
!*
!     ------------------------------------------------------------------

!        2.       RETURN
!                 ------

      RETURN
      END SUBROUTINE PREINTAD
