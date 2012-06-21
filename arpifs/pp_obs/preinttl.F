      SUBROUTINE PREINTTL(KDLEN,KSET,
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

!****  PREINTTL  - PREPARATION OF VERTICAL INTERPOLATION, TANGENT LINEAR

!     PREINT    D. VASILJEVIC           02/01/91       ECMWF
!     PREINTTL  M. FISHER               10/06/94       ECMWF

!     PURPOSE
!     -------

!        PREINTTL PREPARES INTERPOLATION FOR ONE SET OF OBSERVATIONS.

!**   INTERFACE
!     ---------

!     SUBROUTINE PREINTTL (KDLEN,..)

!        WHERE KDLEN   = FIRST DIMENSION
!              KSET    = NUMBER (NUMERO) OF THE OBS SET TO BE TREATED
!              POROG   = OROGRAPHY AT OBS. PONTS
!              PRESH   = INCREMENT HALF LEVEL PRESS. AT OBS. POINTS
!              PRESF   = INCREMENT FULL LEVEL PRESS. AT OBS. POINTS
!              PGEOPH  = INCREMENT HALF LEVEL GEOP. AT OBS. POINTS
!              PGEOPF  = INCREMENT FULL LEVEL GEOP. AT OBS. POINTS
!              PXP     = INTERMEDIATE ARRAY (FOR INTERPOLATION IN P)
!              PXPD    = ...........................................
!              PXZ     = INTERMEDIATE ARRAY (FOR INTERPOLATION IN Z)
!              PXZD    = ...........................................
!              PCP     = INCREMENT Cp
!              PRF     = INCREMENT R
!              PKAP    =
!              PUF     = INCREMENT U VALUES (MODEL) AT OB. POINS
!              PVF     = INCREMENT V VALUES (MODEL) AT OB. POINS
!              PTF     = INCREMENT T VALUES (MODEL) AT OB. POINS
!              PQF     = INCREMENT Q VALUES (MODEL) AT OB. POINS
!              PO3F    = INCREMENT O3 VALUES (MODEL) AT OB. POINS
!              PTSTAR  = INCREMENT T*
!              PT0     = INCREMENT T0
!              PDELP   = INCREMENT PRESSURE DIFF. ACROSS LAYERS
!              PRDELP  = INCREMENT INVERSE OF THE ABOVE
!              PLNPR   = INCREMENT LOG. OF THE RATIO OF PRESSURE
!              PALPH   = INCREMENT COEFFICIENTS OF THE HYDROSTATICS
!              PRTGR   = INCREMENT FOR PRESS. GRAD. TERM AND ENE. CONV.
!              PRPRE   = INCREMENT INVERSE OF PRESSURE
!              PRPP    = INCREMENT INVERSE OF P(j)*P(j+1)
!              PRESH5  = FIRST GUESS HALF LEVEL PRESS. AT OBS. POINTS
!              PRESF5  = FIRST GUESS FULL LEVEL PRESS. AT OBS. POINTS
!              PGEOPH5 = FIRST GUESS HALF LEVEL GEOP. AT OBS. POINTS
!              PGEOPF5 = FIRST GUESS FULL LEVEL GEOP. AT OBS. POINTS
!              PXP5    = INTERMEDIATE ARRAY (FOR INTERPOLATION IN P)
!              PXPD5   = ...........................................
!              PXZ5    = INTERMEDIATE ARRAY (FOR INTERPOLATION IN Z)
!              PXZD5   = ...........................................
!              PCP5    = FIRST GUESS Cp
!              PRF5    = FIRST GUESS R
!              PKAP5   =
!              PUF5    = FIRST GUESS U VALUES (MODEL) AT OB. POINS
!              PVF5    = FIRST GUESS V VALUES (MODEL) AT OB. POINS
!              PTF5    = FIRST GUESS T VALUES (MODEL) AT OB. POINS
!              PQF5    = FIRST GUESS Q VALUES (MODEL) AT OB. POINS
!              PO3F5   = FIRST GUESS O3 VALUES (MODEL) AT OB. POINS
!              PTSTAR5 = FIRST GUESS T*
!              PT05    = FIRST GUESS T0
!              PDELP5  = FIRST GUESS PRESSURE DIFF. ACROSS LAYERS
!              PRDELP5 = FIRST GUESS INVERSE OF THE ABOVE
!              PLNPR5  = FIRST GUESS LOG. OF THE RATIO OF PRESSURE
!              PALPH5  = FIRST GUESS COEFFICIENTS OF THE HYDROSTATICS
!              PRTGR5  = FIRST GUESS FOR PRESS. GRAD. TERM AND ENE. CONV.
!              PRPRE5  = FIRST GUESS INVERSE OF PRESSURE

!        PREINTTL IIS CALLED FROM UPPERAIR AND SATEM

!**   METHOD
!     ------


!**   EXTERNALS
!     ---------

!        GPPREHTL - COMPUTES HALF LEVEL PRESSURES
!        GPPREFTL - COMPUTES FULL LEVEL PRESSURES
!        PPINITTL - SET-UP AUX. ARRAYS FOR VERTICAL INTERPOLATION
!        GPXYBTL  - COMPUTES AUXILLARY ARRAYS
!        CTSTARTL - COMPUTES STANDARD SURFACE TEMPERATURE AND SURFACE
!                   TEMPERATURE
!        GPRCPTL  -
!        GPGEOTL  -
!        PPINITZTL - SET-UP AUX. ARRAYS FOR VERTICAL INTERPOLATION

!**   MODIFICATIONS
!     -------------
!     E.Andersson 92-06-22 : Introduce SATEM
!     L. Isaksen  96-02-20 : NFLEV --> NFLEVG
!     E.Andersson 96-02-07 : Introduce SCATT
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
     & PRESH  (KDLEN,0:NFLEVG     ),PRESF  (KDLEN,  NFLEVG     )
     & ,PGEOPH (KDLEN,0:NFLEVG     ),PGEOPF (KDLEN,  NFLEVG     )
     & ,PXP    (KDLEN,0:NFLEVG,NPPM),PXPD   (KDLEN,0:NFLEVG,NPPM)
     & ,PXZ    (KDLEN,0:NFLEVG,NPPM),PXZD   (KDLEN,0:NFLEVG,NPPM)
     & ,PCP    (KDLEN,  NFLEVG     ),PRF    (KDLEN,  NFLEVG     )
     & ,PKAP   (KDLEN,  NFLEVG     )
     & ,PALPH  (KDLEN,  NFLEVG     ),PLNPR  (KDLEN,  NFLEVG     )
     & ,PDELP  (KDLEN,  NFLEVG     ),PRDELP (KDLEN,  NFLEVG     )
     & ,PRTGR  (KDLEN,  NFLEVG     )
     & ,PRPRE  (KDLEN,  NFLEVG     ),PRPP   (KDLEN,  NFLEVG     )
     & ,PUF    (KDLEN,  NFLEVG     ),PVF    (KDLEN,  NFLEVG     )
     & ,PTF    (KDLEN,  NFLEVG     ),PQF    (KDLEN,  NFLEVG     )
     & ,PO3F   (KDLEN,  NFLEVG     )
     & ,PTSTAR (KDLEN              )
     & ,PT0    (KDLEN              )

      REAL ZQI(KDLEN,  NFLEVG     ),ZQL(KDLEN,  NFLEVG     )
      INTEGER IOBSTYPE,IABNOB,IPOSM,ISET,ILEN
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

!*          1.1.2 SURFACE PRESSURE

        IF(IOBSTYPE.EQ.NSATEM) THEN
          PRESH(JOBS,NFLEVG) = GSSP(IPOSM)
        ELSEIF(IOBSTYPE.EQ.NSCATT) THEN
          PRESH(JOBS,NFLEVG) = GSCPS(IPOSM)
        ELSE
          PRESH(JOBS,NFLEVG) = GOSP(IPOSM)
        ENDIF

        IF(NLOSP.NE.1) THEN
          PRESH(JOBS,NFLEVG)=PRESH5(JOBS,NFLEVG)*PRESH(JOBS,NFLEVG)
        ENDIF

      ENDDO

      DO JOBS = 1,ILEN
        IABNOB = MABNOB(JOBS,ISET)
        IPOSM  = MAPOMM(IABNOB)

!*          1.1.3 FILL OUT THE AD HOC ARRAYS WITH THE MODEL VALUES FOR
!                 U, V, T, Q AND OZON

        IF(IOBSTYPE.EQ.NSATEM) THEN
          DO JLEV = 1,NFLEVG
            IF(LGSMU) PUF(JOBS,JLEV) = GSMU(JLEV,IPOSM)
            IF(LGSMV) PVF(JOBS,JLEV) = GSMV(JLEV,IPOSM)
            IF(LGSMT) PTF(JOBS,JLEV) = GSMT(JLEV,IPOSM)
            IF(LGSMQ) PQF(JOBS,JLEV) = GSMQ(JLEV,IPOSM)
            IF(LGSMO3) PO3F(JOBS,JLEV) = GSMO3(JLEV,IPOSM)
            IF(.NOT.LGSMU) PUF(JOBS,JLEV) = GSSUL(IPOSM)
            IF(.NOT.LGSMV) PVF(JOBS,JLEV) = GSSVL(IPOSM)
          ENDDO
        ELSEIF(IOBSTYPE.EQ.NSCATT) THEN
          DO JLEV = 1,NFLEVG
            PUF(JOBS,JLEV) = GSCU(IPOSM)
            PVF(JOBS,JLEV) = GSCV(IPOSM)
            PTF(JOBS,JLEV) = GSCT(IPOSM)
            PQF(JOBS,JLEV) = GSCQ(IPOSM)
          ENDDO
        ELSE
          DO JLEV = 1,NFLEVG
            IF(LGOMU) PUF(JOBS,JLEV) = GOMU(JLEV,IPOSM)
            IF(LGOMV) PVF(JOBS,JLEV) = GOMV(JLEV,IPOSM)
            IF(LGOMT) PTF(JOBS,JLEV) = GOMT(JLEV,IPOSM)
            IF(LGOMQ) PQF(JOBS,JLEV) = GOMQ(JLEV,IPOSM)
            IF(LGOMO3) PO3F(JOBS,JLEV) = GOMO3(JLEV,IPOSM)
          ENDDO
        ENDIF

      ENDDO

!*          1.2   COMPUTATION OF HALF LEVEL PRESSURES
 120  CONTINUE
      CALL GPPREHTL(KDLEN,1,ILEN,NFLEVG,VAH,VBH,PRESH)

!*          1.3   SOME OTHER PREPARATIONS FOR INTERPOLATION

      CALL GPXYBTL (KDLEN,1,ILEN,NFLEVG,
     &              VDELB,VC,
     &              PRESH,
     &              PDELP,PRDELP,PLNPR,PALPH,PRTGR,
     &              PRPRE,PRPP,
     &              PRESH5,PDELP5,PRDELP5,PLNPR5,PRPRE5,PRPP5)

!*          1.4   COMPUTATION OF HALF AND FULL LEVEL PRESSURES

      CALL GPPREFTL (KDLEN,1,ILEN,NFLEVG,VAH,VBH
     &              ,PALPH,PRESH,PRESF
     &              ,PALPH5,PRESH5,PRESF5)

!*          1.5   COMPUTION OF THE GEOPOTENTIALS ON THE MODEL LEVELS


!*          1.5.1  PRELIMINARY COMPUTATION

      CALL GPRCPTL (KDLEN,1,ILEN,NFLEVG,
     &              PQF(1,1),ZQI,ZQL,
     &              PCP,PRF,PKAP,
     &              PCP5,PRF5)

!*          1.5.2  GEOP. CALCULATION

      DO JOBS=1,ILEN
        DO JLEV=0,NFLEVG
          PGEOPH(JOBS,JLEV )=0.
        ENDDO
      ENDDO

      CALL GPGEOTL (KDLEN,1,ILEN,NFLEVG,
     &              PGEOPH,PGEOPF,
     &              PTF(1,1),PRF,PLNPR,PALPH,
     &              PTF5(1,1),PRF5,PLNPR5,PALPH5)

!*          1.6   COMPUTION OF AUX. ARRAYS FOR VERTICAL INTERPOLATIONS


!*          1.6.1 VERTICAL INTERPOLATIONS IN P

      CALL PPINITTL (KDLEN,1,ILEN,NFLEVG,
     &               PRESH,PRESF,
     &               PXP,PXPD,
     &               PRESH5,PRESF5,PXP5)

!*          1.6.2 VERTICAL INTERPOLATIONS IN Z

      CALL PPINITZTL (KDLEN,1,ILEN,NFLEVG,
     &                PGEOPH,PGEOPF,
     &                PXZ,PXZD,
     &                PGEOPH5,PGEOPF5,PXZ5)

!*          1.7   COMPUTE T* AND T0

      CALL CTSTARTL (KDLEN,1,ILEN,
     &               PTF(1,NLEXTRAP),PRESH(1,NFLEVG),PRESF(1,NLEXTRAP),
     &               POROG,
     &               PTSTAR,PT0,
     &               PTF5(1,NLEXTRAP),PRESH5(1,NFLEVG),
     &               PRESF5(1,NLEXTRAP))
!*
!     ------------------------------------------------------------------

!        2.       RETURN
!                 ------

      RETURN
      END SUBROUTINE PREINTTL
