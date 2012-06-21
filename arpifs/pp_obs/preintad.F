      SUBROUTINE PREINTAD(KSET,
     &                    POROG,
     &                    PRESH,PRESF,PGEOPH,PGEOPF,
     &                    PXP,PXPD,PXZ,PXZD,PCP,PRF,PKAP,
     &                    PUF,PVF,PTF,PQF,
     &                    PTSTAR,PT0,
     &                    PDELP,PRDELP,PLNPR,PALPH,PRTGR,
     &                    PRPRE,PRPP,
     &                    PRESH5,PRESF5,PGEOPH5,PGEOPF5,
     &                    PXP5,PXPD5,PXZ5,PXZD5,PCP5,PRF5,PKAP5,
     &                    PUF5,PVF5,PTF5,PQF5,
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

!        CALL PREINTAD(KSET,
!    1                 POROG,
!    2                 PRESH,PRESF,PGEOPH,PGEOPF,
!    3                 PXP,PXPD,PXZ,PXZD,PCP,PRF,PKAP,
!    4                 PUF,PVF,PTF,PQF,
!    5                 PTSTAR,PT0,
!    6                 PDELP,PRDELP,PLNPR,PALPH,PRTGR,
!    7                 PRPRE,PRPP,
!    1                 PRESH5,PRESF5,PGEOPH5,PGEOPF5,
!    2                 PXP5,PXPD5,PXZ5,PXZD5,PCP5,PRF5,PKAP5,
!    3                 PUF5,PVF5,PTF5,PQF5,
!    4                 PTSTAR5,PT05,
!    5                 PDELP5,PRDELP5,PLNPR5,PALPH5,PRTGR5,
!    6                 PRPRE5,PRPP5)
!      WHERE KSET    = NUMBER (NUMERO) OF THE OBS SET TO BE TREATED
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
!            ZQIF    =  ..................... ZQIF5
!            ZQLF    =  ..................... ZQLF5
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

!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEVG   ,NPPM
      USE YOMDIMO  , ONLY : NMXLEN
      USE YOMGEM   , ONLY : VBH      ,VAH      ,VC       ,VDELB
      USE YOMDYN   , ONLY : NLOSP
      USE YOMMVO   , ONLY : GOMU     ,GOMV     ,GOMT     ,GOMQ     ,
     &            GOSP     ,GSMT     ,GSMQ     ,GSSP     ,GSSUL    ,
     &            GSSVL    ,GSCU     ,GSCV     ,GSCT     ,GSCQ     ,
     &            GSCPS
      USE YOMOBA   , ONLY : MAPOMM
      USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,MABNOB
      USE YOMCOCTP , ONLY : NSATEM   ,NSCATT

      IMPLICIT LOGICAL(L)
      REAL
     & PRESH5  (NMXLEN,0:NFLEVG     ),PRESF5  (NMXLEN,  NFLEVG     )
     & ,PGEOPH5 (NMXLEN,0:NFLEVG     ),PGEOPF5 (NMXLEN,  NFLEVG     )
     & ,PXP5    (NMXLEN,0:NFLEVG,NPPM),PXPD5   (NMXLEN,0:NFLEVG,NPPM)
     & ,PXZ5    (NMXLEN,0:NFLEVG,NPPM),PXZD5   (NMXLEN,0:NFLEVG,NPPM)
     & ,PCP5    (NMXLEN,  NFLEVG     ),PRF5    (NMXLEN,  NFLEVG     )
     & ,PKAP5   (NMXLEN,  NFLEVG     )
     & ,PALPH5  (NMXLEN,  NFLEVG     ),PLNPR5  (NMXLEN,  NFLEVG     )
     & ,PDELP5  (NMXLEN,  NFLEVG     ),PRDELP5 (NMXLEN,  NFLEVG     )
     & ,PRTGR5  (NMXLEN,  NFLEVG     )
     & ,PRPRE5  (NMXLEN,  NFLEVG     ),PRPP5   (NMXLEN,  NFLEVG     )
     & ,PUF5    (NMXLEN,0:NFLEVG     ),PVF5    (NMXLEN,0:NFLEVG     )
     & ,PTF5    (NMXLEN,0:NFLEVG     ),PQF5    (NMXLEN,0:NFLEVG     )
     & ,ZQIF5   (NMXLEN,0:NFLEVG     ),ZQLF5   (NMXLEN,0:NFLEVG     )
     & ,POROG   (NMXLEN              ),PTSTAR5 (NMXLEN              )
     & ,PT05    (NMXLEN              )
      REAL
     & PRESH   (NMXLEN,0:NFLEVG     ),PRESF   (NMXLEN,  NFLEVG     )
     & ,PGEOPH  (NMXLEN,0:NFLEVG     ),PGEOPF  (NMXLEN,  NFLEVG     )
     & ,PXP     (NMXLEN,0:NFLEVG,NPPM),PXPD    (NMXLEN,0:NFLEVG,NPPM)
     & ,PXZ     (NMXLEN,0:NFLEVG,NPPM),PXZD    (NMXLEN,0:NFLEVG,NPPM)
     & ,PCP     (NMXLEN,  NFLEVG     ),PRF     (NMXLEN,  NFLEVG     )
     & ,PKAP    (NMXLEN,  NFLEVG     )
     & ,PALPH   (NMXLEN,  NFLEVG     ),PLNPR   (NMXLEN,  NFLEVG     )
     & ,PDELP   (NMXLEN,  NFLEVG     ),PRDELP  (NMXLEN,  NFLEVG     )
     & ,PRTGR   (NMXLEN,  NFLEVG     )
     & ,PRPRE   (NMXLEN,  NFLEVG     ),PRPP    (NMXLEN,  NFLEVG     )
     & ,PUF     (NMXLEN,  NFLEVG     ),PVF     (NMXLEN,  NFLEVG     )
     & ,PTF     (NMXLEN,  NFLEVG     ),PQF     (NMXLEN,  NFLEVG     )
     & ,ZQIF    (NMXLEN,  NFLEVG     ),ZQLF    (NMXLEN,  NFLEVG     )
     & ,PTSTAR  (NMXLEN              ),PT0     (NMXLEN              )

!     ------------------------------------------------------------------
!*
!*
!        1.       ADJOINT OF INTERPOLATION PREPARATION
!                 ------------------------------------

      IOBSTYPE = MOD(MTYPOB(KSET),100)
      CALL CTSTARAD(NMXLEN,1,MLNSET(KSET),
     &              PTF(1,NFLEVG-1),PRESH(1,NFLEVG),PRESF(1,NFLEVG-1),
     &              POROG,
     &              PTSTAR,PT0,
     &              PTF5(1,NFLEVG-1),PRESH5(1,NFLEVG),
     &              PRESF5(1,NFLEVG-1))

      CALL PPINITZA(NMXLEN,1,MLNSET(KSET),NFLEVG,
     &              PGEOPH,PGEOPF,
     &              PXZ,PXZD,
     &              PGEOPH5,PGEOPF5,PXZ5)

      CALL PPINITAD(NMXLEN,1,MLNSET(KSET),NFLEVG,
     &              PRESH,PRESF,
     &              PXP,PXPD,
     &              PRESH5,PRESF5,PXP5)

      CALL GPGEOAD(NMXLEN,1,MLNSET(KSET),NFLEVG,
     &             PGEOPH,PGEOPF,
     &             PTF,PRF,PLNPR,PALPH,
     &             PTF5(1,1),PRF5,PLNPR5,PALPH5)

      CALL GPRCPAD(NMXLEN,1,MLNSET(KSET),NFLEVG,
     &             PQF,ZQIF,ZQLF,
     &             PCP,PRF,PKAP,
     &             PCP5,PRF5)

      CALL GPPREFAD(NMXLEN,1,MLNSET(KSET),NFLEVG,VAH,VBH
     &             ,PALPH,PRESH,PRESF
     &             ,PALPH5,PRESH5,PRESF5)

      CALL GPXYBAD(NMXLEN,1,MLNSET(KSET),NFLEVG,
     &             VDELB,VC,
     &             PRESH,
     &             PDELP,PRDELP,PLNPR,PALPH,PRTGR,
     &             PRPRE,PRPP,
     &             PRESH5,PDELP5,PRDELP5,PLNPR5,PRPRE5,PRPP5)

      CALL GPPREHAD(NMXLEN,1,MLNSET(KSET),NFLEVG,VAH,VBH,PRESH)

!*          6.1   STORE THE GRADIENT IN GOM. TABLES - UPPERAIR

      DO JOBS = 1,MLNSET(KSET)
        IABNOB = MABNOB(JOBS,KSET)
        IPOSM = MAPOMM(IABNOB)

        IF(IOBSTYPE.EQ.NSATEM) THEN
!OCL NOALIAS
          DO JLEV = 1,NFLEVG
            GSMT(JLEV,IPOSM) = GSMT(JLEV,IPOSM)+PTF (JOBS,JLEV)
            GSMQ(JLEV,IPOSM) = GSMQ(JLEV,IPOSM)+PQF (JOBS,JLEV)
          ENDDO
        ELSEIF(IOBSTYPE.EQ.NSCATT) THEN
          CONTINUE
        ELSE
!OCL NOALIAS
          DO JLEV = 1,NFLEVG
            GOMU(JLEV,IPOSM) = GOMU(JLEV,IPOSM)+PUF (JOBS,JLEV)
            GOMV(JLEV,IPOSM) = GOMV(JLEV,IPOSM)+PVF (JOBS,JLEV)
            GOMT(JLEV,IPOSM) = GOMT(JLEV,IPOSM)+PTF (JOBS,JLEV)
            GOMQ(JLEV,IPOSM) = GOMQ(JLEV,IPOSM)+PQF (JOBS,JLEV)
          ENDDO
        ENDIF

      ENDDO

!*          6.1.3 STORE THE GRADIENT WITH RESPECT TO SUR. VARIABLES

!OCL NOVREC
!OCL NOALIAS
      DO JOBS = 1,MLNSET(KSET)
        IABNOB = MABNOB(JOBS,KSET)
        IPOSM = MAPOMM(IABNOB)

        IF(NLOSP.EQ.1)         THEN
          ZPRES=PRESH(JOBS,NFLEVG)
        ELSE
          ZPRES=PRESH5(JOBS,NFLEVG)*PRESH(JOBS,NFLEVG)
        ENDIF

        IF(IOBSTYPE.EQ.NSATEM) THEN
          GSSP(IPOSM) = GSSP(IPOSM)+ZPRES
!         GSSUL(IPOSM) = GSSUL(IPOSM)+PUF (JOBS,1)
!         GSSVL(IPOSM) = GSSVL(IPOSM)+PVF (JOBS,1)
          GSSUL(IPOSM) = GSSUL(IPOSM)+0.
          GSSVL(IPOSM) = GSSVL(IPOSM)+0.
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
