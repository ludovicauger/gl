      SUBROUTINE PREINTS(KSET,
     &                  PRESH5,PRESF5,
     &                  PUF5,PVF5,PTF5,PQF5,PQN5,
     &                  PTS5,
     &                  PCP5,PRF5,PKAP5,
     &                  PWS5,PVEG5,PWL5,
     &                  PSN5,PSLM5,PZ05,
     &                  PES5,PCPTGZ5,PWET5,PQS5,PCPTS5,PAPHI5,
     &                  PRI5,PBN5,PBM5,PBH5,
     &                  PLNPR5,PALPH5)

!****  PREINTS  - PREPARATION FOR THE SURFACE INTERPOLATION

!     CARLA CARDINALI         18/03/92       ECMWF

!     PURPOSE
!     -------

!        PREINT PREPARES INTERPOLATION FOR ONE SET OF
!        SYNOP OBSERVATIONS.

!**   INTERFACE
!     ---------

!        CALL PREINTS(KSET,
!       1             PRESH5,PRESF5,
!       2             PUF5,PVF5,PTF5,PQF5,
!       3             PTS5,
!       4             PCP5,PRF5,PKAP5,
!       5             PWS5,PVEG5,PWL5,
!       6             PSN5,PSLM5,PZ05,
!       7             PCPTGZ5,PWET5,PQS5,PCPTS5,PAPHI5,
!       8             PRI5,PBN5,PBM5,PBH5,
!       9             PLNPR5,PALPH5)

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
!     E.Andersson 96-02-01  Incorporating Scat in SURFACEO
!     L. Isaksen  96-02-20  NFLEV --> NFLEVG
!     M. Fisher   96-05-16  Fill from GSTS5, etc. if in tangent linear
!        MODIFICATION : P. MOLL 18 juillet 1996  ACHMT transplantation
!                                (modification of surbound and exchco)
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEVG
      USE YOMDIMO  , ONLY : NMXLEN
      USE YOMMVO   , ONLY : GOSTS    ,GOSWS    ,GOSSN    ,GOSZ0    ,
     &            GOSWL    ,GOSTS5   ,GOSWS5   ,GOSSN5   ,GOSZ05   ,
     &            GOSWL5   ,GSCTS    ,GSCTS5
      USE YOMOBA   , ONLY : MAPOMM
      USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,MABNOB
      USE YOMOBS   , ONLY : LSCASUR
      USE YOMCTOBS , ONLY : ECLSMA   ,ECVEGE
      USE YOMCST   , ONLY : RG
      USE YOMCOCTP , ONLY : NSCATT
      USE YOMVRTL  , ONLY : LTLINT   ,LOBSTL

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

      REAL ZQI(NMXLEN,  NFLEVG  ),ZQL(NMXLEN,  NFLEVG  )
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

        PVEG5(JOBS)=ECVEGE(IABNOB)
        PSLM5(JOBS)=ECLSMA(IABNOB)

        IF(IOBSTYPE.EQ.NSCATT) THEN
          IF (LTLINT .AND. LOBSTL) THEN
            PTS5 (JOBS)=GSCTS5(IPOSM)
          ELSE
            PTS5 (JOBS)=GSCTS (IPOSM)
          ENDIF
          PWS5 (JOBS)=0.
          PWL5 (JOBS)=0.
          PSN5 (JOBS)=0.
          PZ05 (JOBS)=5.E-5
        ELSE
          IF (LTLINT .AND. LOBSTL) THEN
            PTS5 (JOBS)=GOSTS5(IPOSM)
            PWS5 (JOBS)=GOSWS5(IPOSM)/1000.
            PWL5 (JOBS)=GOSWL5(IPOSM)/2000.
            PSN5 (JOBS)=GOSSN5(IPOSM)/1000.
            PZ05 (JOBS)=GOSZ05(IPOSM)/RG
          ELSE
            PTS5 (JOBS)=GOSTS (IPOSM)
            PWS5 (JOBS)=GOSWS (IPOSM)/1000.
            PWL5 (JOBS)=GOSWL (IPOSM)/2000.
            PSN5 (JOBS)=GOSSN (IPOSM)/1000.
            PZ05 (JOBS)=GOSZ0 (IPOSM)/RG
          ENDIF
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

!     CALL GPRCP(NMXLEN,1,MLNSET(KSET),NFLEV,PQF5(1,1),ZQI,ZQL,
!    W                 PCP5,PRF5,PKAP5)

!*          2.3 COMPUTE THE GEOPOTENTIAL ON MODEL LEVELS

      DO JOBS=1,MLNSET(KSET)
        DO JLEV=0,NFLEVG
          ZAPHIH5(JOBS,JLEV)=0.
        ENDDO
      ENDDO
      CALL GPGEO(NMXLEN,1,MLNSET(KSET),NFLEVG,ZAPHIH5,PAPHI5,PTF5(1,1),
     & PRF5,PLNPR5,PALPH5)

!*          2.3.1 COMPUTE THE ROUGHNESS LENGTH OVER SEA

      CALL ROUSEA(NMXLEN,1,MLNSET(KSET),NFLEVG,PAPHI5(1,NFLEVG),
     & PUF5(1,NFLEVG),PVF5(1,NFLEVG),PSLM5,
     & PZ05)

!*         2.4    NEW THERMODYNAMIC VARIABLE AND BOUNDARY CONDITIONS.

      CALL QNEG(NMXLEN,1,MLNSET(KSET),NFLEVG,PQF5(1,NFLEVG),
     &          PQN5(1,NFLEVG))
      CALL SURBOUND(
     &              NMXLEN,1,MLNSET(KSET),NFLEVG,
     &              PAPHI5(1,NFLEVG),PQN5(1,NFLEVG),PTF5(1,NFLEVG),
     &              PTS5,PRESH5(1,NFLEVG),
     &              PWS5,PVEG5,PWL5,
     &              PSN5,PSLM5,
     &              PES5(1,1),PCPTGZ5,PWET5,PQS5,PCPTS5)

!*         2.5    COMPUTATION OF THE MODIFIED ROUGHNESS LENGTHS.

      CALL EXCHCO(
     & NMXLEN,1,MLNSET(KSET),NFLEVG,
     & PQN5(1,NFLEVG),PTF5(1,NFLEVG),
     & PAPHI5(1,NFLEVG),ZAPHIH5(1,NFLEVG),PRF5(1,NFLEVG),
     & PTS5,PUF5(1,NFLEVG),PVF5(1,NFLEVG),PZ05,
     & PWET5,PQS5,
     & PRI5,PBN5,PBM5,PBH5)
!*
!     ------------------------------------------------------------------

!        9.       RETURN
!                 ------

 9    CONTINUE
      RETURN
      END SUBROUTINE PREINTS
