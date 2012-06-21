SUBROUTINE PREINTS(KDLEN,KLEN,KSET,&
                   &PRESH5,PRESF5,&
                   &PUF5,PVF5,PTF5,PQF5,PQN5,&
                   &PTS5,PSST5,&
                   &PCP5,PRF5,PKAP5,&
                   &PWS5,PVEG5,PCI5,PWL5,&
                   &PSN5,PSLM5,PZ05,&
                   &PES5,PCPTGZ5,PWET5,PQS5,PCPTS5,PAPHI5,&
                   &PRI5,PBN5,PBM5,PBH5,&
                   &PLNPR5,PALPH5)

!****  PREINTS  - PREPARATION FOR THE SURFACE INTERPOLATION

!     CARLA CARDINALI         18/03/92       ECMWF

!     PURPOSE
!     -------

!        PREINT PREPARES INTERPOLATION FOR ONE SET OF
!        SYNOP OBSERVATIONS.

!**   INTERFACE
!     ---------

!        CALL PREINTS(KDLEN,KLEN,KSET,
!       1             PRESH5,PRESF5,
!       2             PUF5,PVF5,PTF5,PQF5,
!       3             PTS5,PSST5,
!       4             PCP5,PRF5,PKAP5,
!       5             PWS5,PVEG5,PCI5,PWL5,
!       6             PSN5,PSLM5,PZ05,
!       7             PCPTGZ5,PWET5,PQS5,PCPTS5,PAPHI5,
!       8             PRI5,PBN5,PBM5,PBH5,
!       9             PLNPR5,PALPH5)

!        WHERE KDLEN   = FIRST DIMENSION (OBSERVATIONS)
!              KLEN    = ACTUAL NUMBER OF OBSERVATIONS
!              KSET    = NUMBER (NUMERO) OF THE OBS SET TO BE TREATED
!              PRESH5  = HALF LEVEL PRESS. AT OBS. POINTS
!              PRESF5  = FULL LEVEL PRESS. AT OBS. POINTS
!              PUF5    = U VALUES (MODEL) AT OB. POINS
!              PVF5    = V VALUES (MODEL) AT OB. POINS
!              PTF5    = T VALUES (MODEL) AT OB. POINS
!              PQF5    = Q VALUES (MODEL) AT OB. POINS
!              PTS5    = SURFACE TEMPERATURE
!              PSST5   = SURFACE TEMPERATURE OVER SEA (duplicated obs)
!              PCP5    = Cp
!              PRF5    = R
!              PKAP5   =
!              PWS5    = SOIL WETNESS
!              PVEG5   = VEGETATION
!              PCI5    = Sea-ice fraction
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
!     E.Andersson 96-02-01 : Incorporating Scat in SURFACEO
!     L. Isaksen  96-02-20 : NFLEV --> NFLEVG
!     M. Fisher   96-05-16 : Fill from GSTS5, etc. if in tangent linear
!     P. MOLL     96-07-18 : ACHMT transplantation
!                            (modification of surbound and exchco)
!     E.Andersson 97-11-17 : Flexible GOM arrays. Model Z0 for SCAT.
!     E.Andersson 97-11-17 : Use model's Z0.
!     P. Moll     99-08-02 : ACHMT final transplantation
!     E. Gerard   99-05-05 : Interpolation of SATEM type obs.
!     P. Viterbo  99-09-01 : Surface tiles.
!     F.Taillefer 02-05-22 : Add array for SST
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG
USE YOMMVO   , ONLY : GOSTS    ,GOSWS    ,GOSSN    ,GOSZ0    ,GOSWL    ,&
                     &GOSTS5   ,GOSWS5   ,GOSSN5   ,GOSZ05   ,GOSWL5   ,&
                     &GSSTS    ,GSSWS    ,GSSSN    ,GSSZ0    ,GSSWL    ,&
                     &GSSTS5   ,GSSWS5   ,GSSSN5   ,GSSZ05   ,GSSWL5   ,&
                     &GSCTS    ,GSCZ0    ,GOSST    ,&
                     &GSCTS5   ,GSCZ05
USE YOMOBSET , ONLY : MTYPOB
USE YOMOBS   , ONLY : LCACHMT
USE YOMCTOBS , ONLY : ECLSMA   ,ECVEGE   ,&
                     &ECCI     ,ECCVH    ,ECCVL    ,ECTVH    ,ECTVL
USE YOMCT0B  , ONLY : LECMWF
USE YOMCST   , ONLY : RG
USE YOMCOCTP , ONLY : NSCATT   ,NSATEM
USE YOMVRTL  , ONLY : LTLINT   ,LOBSTL
USE YOESOIL  , ONLY : RTFREEZSICE
USE YOEVEG   , ONLY : RVCOV
USE YOMDB

IMPLICIT NONE

INTEGER_M, INTENT(IN) :: KSET,KDLEN,KLEN
REAL_B :: PRESH5  (KDLEN,0:NFLEVG ),PRESF5  (KDLEN,  NFLEVG )&
        &,PALPH5  (KDLEN,  NFLEVG ),PLNPR5  (KDLEN,  NFLEVG )&
        &,PUF5    (KDLEN,0:NFLEVG ),PVF5    (KDLEN,0:NFLEVG )&
        &,PTF5    (KDLEN,0:NFLEVG ),PQF5    (KDLEN,0:NFLEVG )&
        &,ZAPHIH5 (KDLEN,0:NFLEVG ),PRF5    (KDLEN,  NFLEVG )&
        &,PCP5    (KDLEN,  NFLEVG ),PTS5    (KDLEN          )&
        &,PWS5    (KDLEN          ),PKAP5   (KDLEN,  NFLEVG )&
        &,PVEG5   (KDLEN          ),PCI5    (KDLEN          )&
        &,PWL5    (KDLEN          ),PSST5   (KDLEN          )&
        &,PSN5    (KDLEN          ),PSLM5   (KDLEN          )&
        &,PZ05    (KDLEN          ),PAPHI5  (KDLEN,  NFLEVG )&
        &,PCPTGZ5 (KDLEN          ),PWET5   (KDLEN          )&
        &,PQS5    (KDLEN          ),PCPTS5  (KDLEN          )&
        &,PRI5    (KDLEN          ),PBN5    (KDLEN          )&
        &,PBM5    (KDLEN          ),PBH5    (KDLEN          )&
        &,PQN5    (KDLEN,0:NFLEVG ),PES5    (KDLEN,2        )

INTEGER_M :: IOBSTYPE,IABNOB,IPOSM,ILEN,ISET,JOBS

#include "openmp_obs.h"

!     ------------------------------------------------------------------
!*       1.       PREPARATION OF INTERPOLATION
!                 ----------------------------

ISET = ABS(KSET)
ILEN = KLEN

!   KSET < 0 INDICATES THAT MODEL DATA HAVE ALREADY BEEN FILLED
IF (KSET >= 0) THEN
IOBSTYPE = MOD(MTYPOB(ISET),100)

!*          1.1   FIND OUT RELEVANT ARRAYS FOR EACH OBSERVATION
!*                Some of the surface parameters are not available for
!*                SCAT data, but that doesn't matter because all SCAT 
!*                data are over sea (No snow, no soil wetness...).
!*                Sea-Z0 could be calculated by ROUSEA, below.

  DO JOBS = 1,ILEN
    IABNOB = MOBHDR(JOBS,MDB_ABNOB_AT_INDEX)
    IPOSM  = MOBHDR(JOBS,MDB_MAPOMM_AT_INDEX)

    IF (IOBSTYPE == NSCATT) THEN
      IF (LTLINT .AND. LOBSTL) THEN
        PTS5 (JOBS)=GSCTS5(IPOSM)
        PZ05 (JOBS)=GSCZ05(IPOSM)
      ELSE
        PTS5 (JOBS)=GSCTS(IPOSM)
        PZ05 (JOBS)=GSCZ0(IPOSM)
      ENDIF
      PWS5 (JOBS)=_ZERO_
      PWL5 (JOBS)=_ZERO_
      PSN5 (JOBS)=_ZERO_
    ELSEIF (IOBSTYPE == NSATEM) THEN
      IF (LTLINT .AND. LOBSTL) THEN
        PTS5 (JOBS)=GSSTS5(IPOSM)
        PWS5 (JOBS)=GSSWS5(IPOSM)
        PWL5 (JOBS)=GSSWL5(IPOSM)
        PSN5 (JOBS)=GSSSN5(IPOSM)
        PZ05 (JOBS)=GSSZ05(IPOSM)
      ELSE
        PTS5 (JOBS)=GSSTS (IPOSM)
        PWS5 (JOBS)=GSSWS (IPOSM)
        PWL5 (JOBS)=GSSWL (IPOSM)
        PSN5 (JOBS)=GSSSN (IPOSM)
        PZ05 (JOBS)=GSSZ0 (IPOSM)
      ENDIF
    ELSE
      IF (LTLINT .AND. LOBSTL) THEN
        PTS5 (JOBS)=GOSTS5(IPOSM)
        PWS5 (JOBS)=GOSWS5(IPOSM)
        PWL5 (JOBS)=GOSWL5(IPOSM)
        PSN5 (JOBS)=GOSSN5(IPOSM)
        PZ05 (JOBS)=GOSZ05(IPOSM)
      ELSE
        PTS5 (JOBS)=GOSTS (IPOSM)
        PWS5 (JOBS)=GOSWS (IPOSM)
        PWL5 (JOBS)=GOSWL (IPOSM)
        PSN5 (JOBS)=GOSSN (IPOSM)
        PZ05 (JOBS)=GOSZ0 (IPOSM)
        PSST5(JOBS)=GOSST (IPOSM)
      ENDIF
    ENDIF
    IF (LECMWF) THEN
      PWS5(JOBS)=PWS5(JOBS)/1000._JPRB
      PWL5(JOBS)=PWL5(JOBS)/2000._JPRB
      PSN5(JOBS)=PSN5(JOBS)/1000._JPRB
      PZ05(JOBS)=PZ05(JOBS)/RG
!  fudge VEG, because it is only used for SURBOUND, which does not reflect
!  the ECMWF surface parameterization, anyhow. If it is needed for some
!  more serious purpose, the arrays TVL,TVH,CVL,CVH should be ouput of
!  this routine
      PCI5(JOBS)=ECCI(IABNOB)
      PVEG5(JOBS)=&
       &ECCVH(IABNOB)*RVCOV(NINT(ECTVH(IABNOB)))+&
       &ECCVL(IABNOB)*RVCOV(NINT(ECTVL(IABNOB)))
    ELSE
      PVEG5(JOBS)=ECVEGE(IABNOB)
      IF (PTS5(JOBS) < RTFREEZSICE) THEN
        PCI5(JOBS)=1.
      ELSE
        PCI5(JOBS)=0.
      ENDIF
    ENDIF
    PSLM5(JOBS)=ECLSMA(IABNOB)
  ENDDO
ENDIF

!     ------------------------------------------------------------------
!*       2.  PREPARATION OF SURFACE ARRAYS
!            -----------------------------

! IF (.NOT.LECMWF .AND. LCACHMT) RETURN

!*          2.1   FIND OUT POST-PROCESSED GEOPOTENTIAL IN THE LOWER
!                 LEVEL MODEL

!*          2.3 COMPUTE THE GEOPOTENTIAL ON MODEL LEVELS

ZAPHIH5(1:ILEN,NFLEVG)=_ZERO_
CALL GPGEO(KDLEN,1,ILEN,NFLEVG,ZAPHIH5,PAPHI5,PTF5(1,1),PRF5,PLNPR5,PALPH5)

IF (.NOT.LECMWF .AND. LCACHMT) RETURN

!*          2.3.1 COMPUTE THE ROUGHNESS LENGTH OVER SEA

IF (.NOT.LECMWF) THEN
  CALL ROUSEA(KDLEN,1,ILEN,NFLEVG,PAPHI5(1,NFLEVG),&
             &PUF5(1,NFLEVG),PVF5(1,NFLEVG),PSLM5,PZ05)
ENDIF

!*         2.4    NEW THERMODYNAMIC VARIABLE AND BOUNDARY CONDITIONS.

CALL QNEG(KDLEN,1,ILEN,NFLEVG,PQF5(1,NFLEVG),PQN5(1,NFLEVG))
CALL SURBOUND(&
              &KDLEN,1,ILEN,NFLEVG,&
              &PAPHI5(1,NFLEVG),PQN5(1,NFLEVG),PTF5(1,NFLEVG),&
              &PTS5,PRESH5(1,NFLEVG),&
              &PWS5,PVEG5,PWL5,&
              &PSN5,PSLM5,&
              &PES5(1,1),PCPTGZ5,PWET5,PQS5,PCPTS5)

!*         2.5    COMPUTATION OF THE MODIFIED ROUGHNESS LENGTHS.

CALL EXCHCO(&
            &KDLEN,1,ILEN,NFLEVG,&
            &PQN5(1,NFLEVG),PTF5(1,NFLEVG),&
            &PAPHI5(1,NFLEVG),ZAPHIH5(1,NFLEVG),PRF5(1,NFLEVG),&
            &PTS5,PUF5(1,NFLEVG),PVF5(1,NFLEVG),PZ05,&
            &PWET5,PQS5,&
            &PRI5,PBN5,PBM5,PBH5)

!     ------------------------------------------------------------------
RETURN
END SUBROUTINE PREINTS
