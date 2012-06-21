      SUBROUTINE PREINTSTL(KSET,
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

!     SUBROUTINE PREINTS(KSET,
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

!        WHERE KSET    = NUMBER (NUMERO) OF THE OBS SET TO BE TREATED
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

!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEV    ,NFLEVG
      USE YOMDIMO  , ONLY : NMXLEN
      USE YOMMVO   , ONLY : GOSTS    ,GOSWS    ,GOSSN    ,GOSZ0    ,
     &            GOSWL    ,GSCTS
      USE YOMOBA   , ONLY : MAPOMM
      USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,MABNOB
      USE YOMOBS   , ONLY : LSCASUR
      USE YOMCST   , ONLY : RG       ,R
      USE YOMCOCTP , ONLY : NSCATT

      IMPLICIT LOGICAL(L)
      REAL
     & PRESH5  (NMXLEN,0:NFLEVG ),PRESF5  (NMXLEN,  NFLEVG )
     & ,PALPH5  (NMXLEN,  NFLEVG ),PLNPR5  (NMXLEN,  NFLEVG )
     & ,PUF5    (NMXLEN,0:NFLEVG ),PVF5    (NMXLEN,0:NFLEVG )
     & ,PTF5    (NMXLEN,0:NFLEVG ),PQF5    (NMXLEN,0:NFLEVG )
     & ,ZAPHIH5 (NMXLEN,0:NFLEVG ),PRF5    (NMXLEN,  NFLEVG )
     & ,PCP5    (NMXLEN,  NFLEVG ),PTS5    (NMXLEN          )
     & ,PWS5    (NMXLEN          ),PKAP5   (NMXLEN,  NFLEVG )
     & ,PVEG5   (NMXLEN          ),PWL5    (NMXLEN          )
     & ,PSN5    (NMXLEN          ),PSLM5   (NMXLEN          )
     & ,PZ05    (NMXLEN          ),PAPHI5  (NMXLEN,  NFLEVG )
     & ,PCPTGZ5 (NMXLEN          ),PWET5   (NMXLEN          )
     & ,PQS5    (NMXLEN          ),PCPTS5  (NMXLEN          )
     & ,PRI5    (NMXLEN          ),PBN5    (NMXLEN          )
     & ,PBM5    (NMXLEN          ),PBH5    (NMXLEN          )
     & ,PQN5    (NMXLEN,0:NFLEVG ),PES5    (NMXLEN,2        )
      REAL
     & PRESH  (NMXLEN,0:NFLEVG ),PRESF  (NMXLEN,  NFLEVG )
     & ,PALPH  (NMXLEN,  NFLEVG ),PLNPR  (NMXLEN,  NFLEVG )
     & ,PUF    (NMXLEN,  NFLEVG ),PVF    (NMXLEN,  NFLEVG )
     & ,PTF    (NMXLEN,  NFLEVG ),PQF    (NMXLEN,  NFLEVG )
     & ,ZAPHIH (NMXLEN,0:NFLEVG ),PRF    (NMXLEN,  NFLEVG )
     & ,PCP    (NMXLEN,  NFLEVG ),PTS    (NMXLEN          )
     & ,PWS    (NMXLEN          ),PKAP   (NMXLEN,  NFLEVG )
     & ,PVEG   (NMXLEN          ),PWL    (NMXLEN          )
     & ,PSN    (NMXLEN          ),PSLM   (NMXLEN          )
     & ,PZ0    (NMXLEN          ),PAPHI  (NMXLEN,  NFLEVG )
     & ,PCPTGZ (NMXLEN          ),PWET   (NMXLEN          )
     & ,PQS    (NMXLEN          ),PCPTS  (NMXLEN          )
     & ,PRI    (NMXLEN          ),PBN    (NMXLEN          )
     & ,PBM    (NMXLEN          ),PBH    (NMXLEN          )
     & ,PQN    (NMXLEN,NFLEVG   ),PES    (NMXLEN,2        )

      REAL ZQI5(NMXLEN,  NFLEVG  ),ZQL5(NMXLEN,  NFLEVG  )
      REAL ZQI (NMXLEN,  NFLEVG  ),ZQL (NMXLEN,  NFLEVG  )
!*
!        1.       PREPARATION OF INTERPOLATION
!                 ----------------------------

      IOBSTYPE = MOD(MTYPOB(KSET),100)

!*          1.1   FIND OUT RELEVANT ARRAYS FOR EACH OBSERVATION
!*                Some of the surface parameters are not available for
!*                SCAT data, but that doesn't matter because all SCAT
!*                data are over sea (No snow, no soil wetness...).
!*                Sea-Z0 will be calculated by ROUSEA, below.

      DO JOBS = 1,MLNSET(KSET)
        IABNOB = MABNOB(JOBS,KSET)
        IPOSM  = MAPOMM(IABNOB)

        PVEG(JOBS)=0.
        PSLM(JOBS)=0.

        IF(IOBSTYPE.EQ.NSCATT) THEN
          PTS (JOBS)=GSCTS (IPOSM)
          PWS (JOBS)=0.
          PWL (JOBS)=0.
          PSN (JOBS)=0.
          PZ0 (JOBS)=5.E-5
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
      IF(IOBSTYPE.EQ.NSCATT .AND. .NOT.LSCASUR) GOTO 9

!*          2.1   FIND OUT POST-PROCESSED GEOPOTENTIAL IN THE LOWER
!                 LEVEL MODEL

!*          2.2 PRELIMINARY COMPUTATION

!     CALL GPRCP(NMXLEN,1,MLNSET(KSET),NFLEVG,PQF5(1,1),ZQI5,ZQL5,
!    S                 PCP5,PRF5,PKAP5)

!*          2.3 COMPUTE THE GEOPOTENTIAL ON MODEL LEVELS

      DO JOBS=1,MLNSET(KSET)
        DO JLEV=0,NFLEVG
          ZAPHIH5(JOBS,JLEV)=0.
          ZAPHIH(JOBS,JLEV)=0.
        ENDDO
      ENDDO
      CALL GPGEO(NMXLEN,1,MLNSET(KSET),NFLEVG,ZAPHIH5,PAPHI5,PTF5(1,1),
     & PRF5,PLNPR5,PALPH5)
      CALL GPGEOTL (NMXLEN,1,MLNSET(KSET),NFLEVG,
     & ZAPHIH,PAPHI,
     & PTF(1,1),PRF,PLNPR,PALPH,
     & PTF5(1,1),PRF5,PLNPR5,PALPH5)

!*          2.3.1 COMPUTE THE ROUGHNESS LENGTH OVER SEA

      CALL ROUSEATL(NMXLEN,1,MLNSET(KSET),NFLEVG,
     & PAPHI5(1,NFLEVG),PUF5(1,NFLEVG),PVF5(1,NFLEVG),PSLM5,
     & PAPHI(1,NFLEVG),PUF(1,NFLEVG),PVF(1,NFLEVG),
     & PZ0)

!*         2.4    NEW THERMODYNAMIC VARIABLE AND BOUNDARY CONDITIONS.

      CALL QNEGTL(NMXLEN,1,MLNSET(KSET),NFLEVG,
     &          PQF5(1,NFLEVG),
     &          PQF(1,NFLEVG),PQN(1,NFLEVG))
      CALL SURBOUNDTL(
     &              NMXLEN,1,MLNSET(KSET),NFLEVG,
     &              PQN5(1,NFLEVG),PTF5(1,NFLEVG),PTS5,PRESH5(1,NFLEVG),
     &              PQN(1,NFLEVG),PTF(1,NFLEVG),PTS,PRESH(1,NFLEVG),
     &              PAPHI(1,NFLEVG),
     &              PWS5,PVEG5,PWL5,PSN5,PSLM5,
     &              PWS,PVEG,PWL,PSN,
     &              PES5(1,1),PWET5,PQS5,
     &              PWET,PQS,PCPTGZ,PCPTS)

!*         2.5    COMPUTATION OF THE MODIFIED ROUGHNESS LENGTHS.

      CALL EXCHCOTL(
     & NMXLEN,1,MLNSET(KSET),NFLEVG,
     & PQN5(1,NFLEVG),PTF5(1,NFLEVG),
     & PAPHI5(1,NFLEVG),ZAPHIH5(1,NFLEV),PRF5(1,NFLEVG),
     & PTS5,PQN(1,NFLEVG),PTF(1,NFLEVG),
     & PAPHI(1,NFLEVG),ZAPHIH(1,NFLEVG),PRF,PTS,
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
