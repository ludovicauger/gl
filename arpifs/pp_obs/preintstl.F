      SUBROUTINE PREINTSTL(KDLEN,KSET,
     &                  PRESH,PRESF,
     &                  PUF,PVF,PTF,PQF,PQN,PTS,
     &                  PCP,PRF,PKAP,
     &                  PWS,PVEG,PWL,
     &                  PSN,PSLM,PZ0,
     &                  PES,PCPTGZ,PWET,PQS,PCPTS,PAPHI,
     &                  PRI,PBN,PBM,PBH,
     &                  PLNPR,PALPH,
     &                  PRESH5,PRESF5,
     &                  PUF5,PVF5,PTF5,PQF5,PQN5,PTS5,
     &                  PCP5,PRF5,PKAP5,
     &                  PWS5,PVEG5,PWL5,
     &                  PSN5,PSLM5,PZ05,
     &                  PES5,PCPTGZ5,PWET5,PQS5,PCPTS5,PAPHI5,
     &                  PRI5,PBN5,PBM5,PBH5,
     &                  PLNPR5,PALPH5)

!****  PREINTS  - PREPARATION FOR THE SURFACE INTERPOLATION

!     CARLA CARDINALI         18/03/92       ECMWF
!     TANGENT LINEAR VERSION - MIKE FISHER *ECMWF* 13/6/94

!     PURPOSE
!     -------

!        PREINT PREPARES INTERPOLATION FOR ONE SET OF
!        SYNOP OBSERVATIONS.

!**   INTERFACE
!     ---------

!     SUBROUTINE PREINTSTL(KDLEN,KSET,
!    1                  PRESH,PRESF,
!    2                  PUF,PVF,PTF,PQF,PQN,PTS,
!    3                  PCP,PRF,PKAP,
!    4                  PWS,PVEG,PWL,
!    5                  PSN,PSLM,PZ0,
!    6                  PES,PCPTGZ,PWET,PQS,PCPTS,PAPHI,
!    7                  PRI,PBN,PBM,PBH,
!    8                  PLNPR,PALPH,
!    R                  PRESH5,PRESF5,
!    R                  PUF5,PVF5,PTF5,PQF5,PQN5,PTS5,
!    R                  PCP5,PRF5,PKAP5,
!    R                  PWS5,PVEG5,PWL5,
!    R                  PSN5,PSLM5,PZ05,
!    R                  PES5,PCPTGZ5,PWET5,PQS5,PCPTS5,PAPHI5,
!    R                  PRI5,PBN5,PBM5,PBH5,
!    R                  PLNPR5,PALPH5)

!        WHERE KDLEN   = FIRST DIMENSION
!              KSET    = NUMBER (NUMERO) OF THE OBS SET TO BE TREATED
!              PRESH5  = HALF LEVEL PRESS. AT OBS. POINTS
!              PRESF5  = FULL LEVEL PRESS. AT OBS. POINTS
!              PUF5    = U VALUES (MODEL) AT OB. POINS
!              PVF5    = V VALUES (MODEL) AT OB. POINS
!              PTF5    = T VALUES (MODEL) AT OB. POINS
!              PQF5    = Q VALUES (MODEL) AT OB. POINS
!              PTS5    = SURFACE TEMPERATURE
!              PCP5    = Cp
!              PRF5    = R
!              PKAP5   =
!              PWS5    = SOIL WETNESS
!              PVEG5   = VEGETATION
!              PWL5    = SKIN RESERVOIR
!              PSN5    = SNOW DEPTH
!              PSLM5   = SEE/LAND MASK
!              PZ05    = ROUGHNESS LENGTH
!              PCPTGZ5 = STATIC ENERGY (LOWER LEVEL)
!              PWET5   = WETNESS
!              PQS5    = SATURATION HUMIDITY
!              PCPTS5  = STATIC ENERGY AT THE SURFACE
!              PRI5    = RICHARDSON NO.
!              PBN5    = STABILITY FUNCTION (NEUTRAL)
!              PBM5    = DRAG COEFFICIENT FOR MOMENTUM
!              PBH5    = DRAG COEFFICIENT FOR HEAT
!              PLNPR5  = LOG. OF THE RATIO OF PRESSURE
!              PALPH5  = COEFFICIENTS OF THE HYDROSTATICS

!        PREINTS IS CALLED FROM SURFACEO

!**   METHOD
!     ------


!**   EXTERNALS
!     ---------

!        GPRCP      - COMPUTES Cp AND R
!        GPGEO      - COMPUTES GEOPOTENTIAL AT THE MODEL LEVELS
!        ROUSEA     - CORRECTS THE ROUGHNESS LENGTS OVER SEA
!        QNEG       - PUTS NEGATIVE VALUES OF Q EQUAL TO 0
!        SURBOUND   - COMPUTES THE STATIC ENERGY
!        EXCHCO     - COMPUTES STABILITY FUNCTION

!**   MODIFICATIONS
!     -------------
!        MODIFICATION : P. MOLL 18 juillet 1996  ACHMT transplantation
!                                (modification of surbound and exchco)
!     E.Andersson 960201 : Incorporating Scat under SURFACEO
!        L. Isaksen : 96-02-20  NFLEV --> NFLEVG
!     E.Andersson 97-11-17 : Flexible GOM arrays. Model Z0 for SCAT.
!     E.Andersson 97-11-17 : Use model's Z0.

!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEV    ,NFLEVG
      USE YOMDIMO  , ONLY : NMXLEN
      USE YOMMVO   , ONLY : GOSTS    ,GOSWS    ,GOSSN    ,GOSZ0    ,
     &            GOSWL    ,GSCTS    ,GSCZ0
      USE YOMOBA   , ONLY : MAPOMM
      USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,MABNOB
      USE YOMOBS   , ONLY : LSCASUR
      USE YOMCST   , ONLY : RG
      USE YOMCOCTP , ONLY : NSCATT

      IMPLICIT NONE
      INTEGER, INTENT(IN) :: KSET,KDLEN
      REAL
     & PRESH5  (KDLEN,0:NFLEVG ),PRESF5  (KDLEN,  NFLEVG )
     & ,PALPH5  (KDLEN,  NFLEVG ),PLNPR5  (KDLEN,  NFLEVG )
     & ,PUF5    (KDLEN,0:NFLEVG ),PVF5    (KDLEN,0:NFLEVG )
     & ,PTF5    (KDLEN,0:NFLEVG ),PQF5    (KDLEN,0:NFLEVG )
     & ,ZAPHIH5 (KDLEN,0:NFLEVG ),PRF5    (KDLEN,  NFLEVG )
     & ,PCP5    (KDLEN,  NFLEVG ),PTS5    (KDLEN          )
     & ,PWS5    (KDLEN          ),PKAP5   (KDLEN,  NFLEVG )
     & ,PVEG5   (KDLEN          ),PWL5    (KDLEN          )
     & ,PSN5    (KDLEN          ),PSLM5   (KDLEN          )
     & ,PZ05    (KDLEN          ),PAPHI5  (KDLEN,  NFLEVG )
     & ,PCPTGZ5 (KDLEN          ),PWET5   (KDLEN          )
     & ,PQS5    (KDLEN          ),PCPTS5  (KDLEN          )
     & ,PRI5    (KDLEN          ),PBN5    (KDLEN          )
     & ,PBM5    (KDLEN          ),PBH5    (KDLEN          )
     & ,PQN5    (KDLEN,0:NFLEVG ),PES5    (KDLEN,2        )
      REAL
     & PRESH  (KDLEN,0:NFLEVG ),PRESF  (KDLEN,  NFLEVG )
     & ,PALPH  (KDLEN,  NFLEVG ),PLNPR  (KDLEN,  NFLEVG )
     & ,PUF    (KDLEN,  NFLEVG ),PVF    (KDLEN,  NFLEVG )
     & ,PTF    (KDLEN,  NFLEVG ),PQF    (KDLEN,  NFLEVG )
     & ,ZAPHIH (KDLEN,0:NFLEVG ),PRF    (KDLEN,  NFLEVG )
     & ,PCP    (KDLEN,  NFLEVG ),PTS    (KDLEN          )
     & ,PWS    (KDLEN          ),PKAP   (KDLEN,  NFLEVG )
     & ,PVEG   (KDLEN          ),PWL    (KDLEN          )
     & ,PSN    (KDLEN          ),PSLM   (KDLEN          )
     & ,PZ0    (KDLEN          ),PAPHI  (KDLEN,  NFLEVG )
     & ,PCPTGZ (KDLEN          ),PWET   (KDLEN          )
     & ,PQS    (KDLEN          ),PCPTS  (KDLEN          )
     & ,PRI    (KDLEN          ),PBN    (KDLEN          )
     & ,PBM    (KDLEN          ),PBH    (KDLEN          )
     & ,PQN    (KDLEN,NFLEVG   ),PES    (KDLEN,2        )

      INTEGER IOBSTYPE,IABNOB,IPOSM,ILEN,ISET
     &       ,JOBS,JLEV

!     ------------------------------------------------------------------
!*
!        1.       PREPARATION OF INTERPOLATION
!                 ----------------------------

      ISET=ABS(KSET)
      ILEN     = MLNSET(ISET)
      IOBSTYPE = MOD(MTYPOB(ISET),100)

!   KSET < 0 INDICATES THAT MODEL DATA HAVE ALREADY BEEN FILLED
      IF(KSET.LT.0) GOTO 120

!*          1.1   FIND OUT RELEVANT ARRAYS FOR EACH OBSERVATION
!*                Some of the surface parameters are not available for
!*                SCAT data, but that doesn't matter because all SCAT
!*                data are over sea (No snow, no soil wetness...).
!*                Sea-Z0 could be calculated by ROUSEA, below.

      DO JOBS = 1,ILEN
        IABNOB = MABNOB(JOBS,ISET)
        IPOSM  = MAPOMM(IABNOB)

        PVEG(JOBS)=0.
        PSLM(JOBS)=0.

        IF(IOBSTYPE.EQ.NSCATT) THEN
          PTS (JOBS)=GSCTS(IPOSM)
          PZ0 (JOBS)=GSCZ0(IPOSM)/RG
          PWS (JOBS)=0.
          PWL (JOBS)=0.
          PSN (JOBS)=0.
        ELSE
          PTS (JOBS)=GOSTS (IPOSM)
          PWS (JOBS)=GOSWS (IPOSM)/1000.
          PWL (JOBS)=GOSWL (IPOSM)/2000.
          PSN (JOBS)=GOSSN (IPOSM)/1000.
          PZ0 (JOBS)=GOSZ0 (IPOSM)/RG
        ENDIF

      ENDDO
!*
!     ------------------------------------------------------------------

!*       2.  PREPARATION OF SURFACE ARRAYS
!            -----------------------------
 120  CONTINUE
      IF(IOBSTYPE.EQ.NSCATT .AND. .NOT.LSCASUR) GOTO 9

!*          2.1   FIND OUT POST-PROCESSED GEOPOTENTIAL IN THE LOWER
!                 LEVEL MODEL

!*          2.3 COMPUTE THE GEOPOTENTIAL ON MODEL LEVELS

      DO JLEV=0,NFLEVG
        DO JOBS=1,ILEN
          ZAPHIH5(JOBS,JLEV)=0.
          ZAPHIH(JOBS,JLEV)=0.
        ENDDO
      ENDDO
      CALL GPGEO(KDLEN,1,ILEN,NFLEVG,ZAPHIH5,PAPHI5,PTF5(1,1),
     & PRF5,PLNPR5,PALPH5)
      CALL GPGEOTL (KDLEN,1,ILEN,NFLEVG,
     & ZAPHIH,PAPHI,
     & PTF(1,1),PRF,PLNPR,PALPH,
     & PTF5(1,1),PRF5,PLNPR5,PALPH5)

!*          2.3.1 COMPUTE THE ROUGHNESS LENGTH OVER SEA

      CALL ROUSEATL(NMXLEN,1,ILEN,NFLEVG,
     & PAPHI5(1,NFLEVG),PUF5(1,NFLEVG),PVF5(1,NFLEVG),PSLM5,
     & PAPHI(1,NFLEVG),PUF(1,NFLEVG),PVF(1,NFLEVG),
     & PZ0)

!*         2.4    NEW THERMODYNAMIC VARIABLE AND BOUNDARY CONDITIONS.

      CALL QNEGTL(KDLEN,1,ILEN,NFLEVG,
     &          PQF5(1,NFLEVG),
     &          PQF(1,NFLEVG),PQN(1,NFLEVG))
      CALL SURBOUNDTL(
     &              KDLEN,1,ILEN,NFLEVG,
     &              PQN5(1,NFLEVG),PTF5(1,NFLEVG),PTS5,PRESH5(1,NFLEVG),
     &              PQN(1,NFLEVG),PTF(1,NFLEVG),PTS,PRESH(1,NFLEVG),
     &              PAPHI(1,NFLEVG),
     &              PWS5,PVEG5,PWL5,PSN5,PSLM5,
     &              PWS,PVEG,PWL,PSN,
     &              PES5(1,1),PWET5,PQS5,
     &              PWET,PQS,PCPTGZ,PCPTS)

!*         2.5    COMPUTATION OF THE MODIFIED ROUGHNESS LENGTHS.

      CALL EXCHCOTL(
     & KDLEN,1,ILEN,NFLEVG,
     & PQN5(1,NFLEVG),PTF5(1,NFLEVG),
     & PAPHI5(1,NFLEVG),ZAPHIH5(1,NFLEV),PRF5(1,NFLEVG),
     & PTS5,PQN(1,NFLEVG),PTF(1,NFLEVG),
     & PAPHI(1,NFLEVG),ZAPHIH(1,NFLEVG),PRF(1,NFLEVG),PTS,
     & PUF5(1,NFLEVG),PVF5(1,NFLEVG),PZ05,
     & PUF(1,NFLEVG),PVF(1,NFLEVG),PZ0,
     & PWET5,PQS5,
     & PWET,PQS,
     & PRI5,
     & PBN,PBM,PBH)
!*
!     ------------------------------------------------------------------

!        9.       RETURN
!                 ------

 9    CONTINUE
      RETURN
      END SUBROUTINE PREINTSTL
