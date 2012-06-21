      SUBROUTINE PREINTSAD(KSET,
     &                     PRESH,PRESF,
     &                     PUF,PVF,PTF,PQF,PQN,
     &                     PTS,
     &                     PCP,PRF,PKAP,
     &                     PLNPR,PALPH,
     &                     PCPTGZ,PCPTS,PBN,PBH,PBM,
     &                     PAPHI,PZ0,PWS,PVEG,PWL,PSN,
     &                     PRESH5,PRESF5,
     &                     PUF5,PVF5,PTF5,PQF5,PQN5,
     &                     PES5,PQS5,PCPTGZ5,PCPTS5,
     &                     PZ05,PWS5,PVEG5,PWL5,PSN5,PSLM5,
     &                     PTS5,
     &                     PLNPR5,PALPH5,
     &                     PAPHI5,PWET5,PCP5,PRF5,PKAP5,
     &                     PRI5,PBN5,PBM5,PBH5)

!****  PREINTSAD  - ADJOINT OF PREINTS

!     CARLA CARDINALI            18/03/92       ECMWF

!     PURPOSE
!     -------

!        ADJOINT CALCULATION OF INTERPOLATION PREPARATION.

!**   INTERFACE
!     ---------

!        CALL PREINTSAD(KSET,
!    1                  PRESH,PRESF,
!    2                  PUF,PVF,PTF,PQF,PQN,
!    3                  PTS,
!    4                  PCP,PRF,PKAP,
!    5                  PLNPR,PALPH,
!    6                  PCPTGZ,PCPTS,
!    7                  PAPHI,PZ0,PWS,PVEG,PWL,PSN,
!    8                  PRESH5,PRESF5,
!    9                  PUF5,PVF5,PTF5,PQF5,PQN5,
!    1                  PQS5,PCPTGZ5,PCPTS5,
!    2                  PZ05,PWS5,PVEG5,PWL5,PSN5,PSLM5,
!    3                  PTS5,
!    4                  PLNPR5,PALPH5,
!    5                  PAPHI5,PWET5,PCP5,PRF5,PKAP5,
!    6                  PRI5,PBN5,PBM5,PBH5)
!      WHERE KSET    = NUMBER (NUMERO) OF THE OBS SET TO BE TREATED
!            PRESH   =  GRAD. WITH RESPECT TO PRESH5
!            PRESF   =  ..................... PRESF5
!            PUF     =  ..................... PUF5
!            PVF     =  ..................... PVF5
!            PTF     =  ..................... PTF5
!            PQF     =  ..................... PQF5
!            ZQIF    =  ..................... ZQIF5
!            ZQLF    =  ..................... ZQLF5
!            PQN     =  ..................... PQN5
!            PTS     =  ..................... PTS5
!            PCP     =  ..................... PCP5
!            PRF     =  ..................... PRF5
!            PKAP    =  ..................... PKAP5
!            PLNPR   =  ..................... PLNPR5
!            PALPH   =  ..................... PLAPH5
!            PCPTGZ  =  ..................... PCPTGZ5
!            PCPTS   =  ..................... PCPTS5
!            PAPHI   =  ..................... PAPHI5
!            PZ0     =  ..................... PZ05
!            PWS     =  ..................... PWS5
!            PVEG    =  ..................... PVEG5
!            PWL     =  ..................... PWL5
!            PSN     =  ..................... PSN5
!            PRESH5  = HALF LEVEL PRESS. AT OBS. POINTS
!            PRESF5  = FULL LEVEL PRESS. AT OBS. POINTS
!            PUF5    = U VALUES (MODEL) AT OB. POINS
!            PVF5    = V VALUES (MODEL) AT OB. POINS
!            PTF5    = T VALUES (MODEL) AT OB. POINS
!            PQF5    = Q VALUES (MODEL) AT OB. POINS
!            ZQIF5   = Qi VALUES (MODEL) AT OB. POINS
!            ZQLF5   = Ql VALUES (MODEL) AT OB. POINS
!            PQN5    = Q WITHOUT NEGATIVE VALUES (MODEL) AT OB. POINS
!            PTS5    = SURFACE TEMPERATURE
!            PCP5    = Cp
!            PRF5    = R
!            PKAP5   =
!            PWSF5   = SOIL WETNESS
!            PVEGF5  = VEGETATION
!            PWLF5   = SKIN RESERVOIR
!            PSNF5   = SNOW DEPTH
!            PSLMF5  = SEE/LAND MASK
!            PZ05    = ROUGHNESS LENGTH
!            PCPTGZ5 = STATIC ENERGY (LOWER LEVEL)
!            PWET5   = WETNESS
!            PQS5    = SATURATION HUMIDITY
!            PCPTS5  = STATIC ENERGY AT THE SURFACE
!            PRI5    = RICHARDSON NO.
!            PBN5    = STABILITY FUNCTION (NEUTRAL)
!            PBM5    = DRAG COEFFICIENT FOR MOMENTUM
!            PBH5    = DRAG COEFFICIENT FOR HEAT
!            PLNPR5  = LOG. OF THE RATIO OF PRESSURE
!            PALPH5  = COEFFICIENTS OF THE HYDROSTATICS

!        PREINTSAD IS CALLED FROM SURFACEO.

!**   METHOD
!     ------


!**   EXTERNALS
!     ---------
!        EXCHCOAD    - ADJOINT OF EXCHCO
!        SURBOUNDAD  - ADJOINT OF SURBOUND
!        GPGEOAD     - ADJOINT OF GPGEO
!        GPRCPAD     - ADJOINT OF GPRCP

!**   MODIFICATIONS
!     -------------
!        MODIFICATION : P. MOLL 18 juillet 1996  ACHMT transplantation
!                                (modification of surbound and exchco)
!     E.Andersson 960201 : Incorporating Scat under SURFACEO
!        L. Isaksen : 96-02-20  NFLEV --> NFLEVG

!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEVG
      USE YOMDIMO  , ONLY : NMXLEN
      USE YOMMVO   , ONLY : GOSTS    ,GOSWS    ,GOSSN    ,GOSZ0    ,
     &            GOSWL    ,GSCTS
      USE YOMOBA   , ONLY : MAPOMM
      USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,MABNOB
      USE YOMOBS   , ONLY : LSCASUR
      USE YOMCTOBS , ONLY : ECVEGE
      USE YOMCST   , ONLY : RG       ,R
      USE YOMCOCTP , ONLY : NSCATT

      IMPLICIT LOGICAL(L)
      REAL
     & PRESH5  (NMXLEN,0:NFLEVG ),PRESF5  (NMXLEN,  NFLEVG )
     & ,PALPH5  (NMXLEN,  NFLEVG ),PLNPR5  (NMXLEN,  NFLEVG )
     & ,PUF5    (NMXLEN,0:NFLEVG ),PVF5    (NMXLEN,0:NFLEVG )
     & ,PTF5    (NMXLEN,0:NFLEVG ),PQF5    (NMXLEN,0:NFLEVG )
     & ,ZQIF5   (NMXLEN,0:NFLEVG ),ZQLF5   (NMXLEN,0:NFLEVG )
     & ,PQS5    (NMXLEN          ),PTS5    (NMXLEN          )
     & ,PAPHI5  (NMXLEN,NFLEVG   ),PZ05    (NMXLEN          )
     & ,PWET5   (NMXLEN          ),PRI5    (NMXLEN          )
     & ,PBN5    (NMXLEN          ),PBM5    (NMXLEN          )
     & ,PBH5    (NMXLEN          ),PCPTGZ5 (NMXLEN          )
     & ,PWS5    (NMXLEN          ),PCPTS5  (NMXLEN          )
     & ,PWL5    (NMXLEN          ),PVEG5   (NMXLEN          )
     & ,PSN5    (NMXLEN          ),PSLM5   (NMXLEN          )
     & ,PRF5    (NMXLEN,NFLEVG   ),PCP5    (NMXLEN,NFLEVG   )
     & ,PKAP5   (NMXLEN,NFLEVG   ),PQN5    (NMXLEN,0:NFLEVG )
     & ,PES5    (NMXLEN,2        ),ZAPHIH5 (NMXLEN,0:NFLEVG )
      REAL
     & PRESH   (NMXLEN,0:NFLEVG ),PRESF   (NMXLEN,  NFLEVG )
     & ,PALPH   (NMXLEN,  NFLEVG ),PLNPR   (NMXLEN,  NFLEVG )
     & ,PUF     (NMXLEN,  NFLEVG ),PVF     (NMXLEN,  NFLEVG )
     & ,PTF     (NMXLEN,  NFLEVG ),PQF     (NMXLEN,  NFLEVG )
     & ,ZQIF    (NMXLEN,  NFLEVG ),ZQLF    (NMXLEN,  NFLEVG )
     & ,ZQS     (NMXLEN          ),ZAPHIH  (NMXLEN,0:NFLEVG )
     & ,PCPTGZ  (NMXLEN          ),PCPTS   (NMXLEN          )
     & ,PWS     (NMXLEN          ),PZ0     (NMXLEN          )
     & ,PWL     (NMXLEN          ),PVEG    (NMXLEN          )
     & ,PSN     (NMXLEN          ),PAPHI   (NMXLEN,NFLEVG   )
     & ,ZWET    (NMXLEN          ),PTS     (NMXLEN          )
     & ,ZFLDH   (NMXLEN,0:NFLEVG ),PRF     (NMXLEN,NFLEVG   )
     & ,PCP     (NMXLEN,NFLEVG   ),PKAP    (NMXLEN,NFLEVG   )
     & ,PQN     (NMXLEN,  NFLEVG ),PBH     (NMXLEN          )
     & ,PBN     (NMXLEN          ),PBM     (NMXLEN          )

!     ------------------------------------------------------------------

!*        1. ARRAYS INITIALIZATION

      IOBSTYPE = MOD(MTYPOB(KSET),100)
      IF(IOBSTYPE.EQ.NSCATT .AND. .NOT.LSCASUR) GOTO 3

      DO  JOBS = 1,NMXLEN
        ZFLDH(JOBS,0)=0.0
        ZQS(JOBS)=0.
        ZWET(JOBS)=0.
        DO JLEV=1,NFLEVG
          ZFLDH(JOBS,JLEV)=0.0
        ENDDO
      ENDDO

      DO JOBS=1,MLNSET(KSET)
        DO JLEV=0,NFLEVG
          ZAPHIH5(JOBS,JLEV)=0.
          ZAPHIH(JOBS,JLEV)=0.
        ENDDO
      ENDDO

      CALL GPGEO(NMXLEN,1,MLNSET(KSET),NFLEVG,ZAPHIH5,PAPHI5,PTF5(1,1),
     &             PRF5,PLNPR5,PALPH5)

!*         2. ADJOINT OF THE TANGENT LINEAR OF
!             THE THERMODINAMIC VARIABLES AND DRAG COEFFICIENTS
      CALL EXCHCOAD    (
     & NMXLEN,1,MLNSET(KSET),NFLEVG,
     & PQN5(1,NFLEVG),PTF5(1,NFLEVG),
     & PAPHI5(1,NFLEVG),ZAPHIH5(1,NFLEVG),PRF5(1,NFLEVG),
     & PTS5,PQN(1,NFLEVG),PTF(1,NFLEVG),
     & PAPHI(1,NFLEVG),ZAPHIH(1,NFLEVG),PRF,PTS,
     & PUF5(1,NFLEVG),PVF5(1,NFLEVG),PZ05,
     & PUF(1,NFLEVG),PVF(1,NFLEVG),PZ0,
     & PWET5,PQS5,
     & ZWET,ZQS,
     & PRI5,
     & PBN,PBM,PBH)
      CALL SURBOUNDAD  (
     & NMXLEN,1,MLNSET(KSET),NFLEVG,
     & PQN5(1,NFLEVG),PTF5(1,NFLEVG),PTS5,PRESH5(1,NFLEVG),
     & PQN(1,NFLEVG),PTF(1,NFLEVG),PTS,PRESH(1,NFLEVG),
     & PAPHI(1,NFLEVG),
     & PWS5,PVEG5,PWL5,PSN5,PSLM5,
     & PWS,PVEG,PWL,PSN,
     & PES5(1,1),PWET5,PQS5,
     & ZWET,ZQS,
     & PCPTGZ,PCPTS)

      CALL QNEGAD(NMXLEN,1,MLNSET(KSET),NFLEVG,
     &            PQF5(1,NFLEVG),PQF(1,NFLEVG),PQN(1,NFLEVG))

!*          2.1  ADJOINT OF THE ROUGHNESS LENGTH OVER SEA

      CALL ROUSEAAD(NMXLEN,1,MLNSET(KSET),NFLEVG,
     &             PAPHI5(1,NFLEVG),PUF5(1,NFLEVG),PVF5(1,NFLEVG),PSLM5,
     &             PAPHI(1,NFLEVG),PUF(1,NFLEVG),PVF(1,NFLEVG),
     &             PZ0)

!*          2.2  ADJOINT OF THE POST-PROCESSING OF THE GEOPOTENTIAL

      CALL GPGEOAD(NMXLEN,1,MLNSET(KSET),NFLEVG,ZAPHIH,PAPHI,PTF,PRF,
     &           PLNPR,PALPH,PTF5(1,1),PRF5,PLNPR5,PALPH5)

!*       2.3   ADJOINT OF ZRF.

!     CALL GPRCPAD(NMXLEN,1,MLNSET(KSET),NFLEVG,PQF,ZQIF,ZQLF,
!    1             PCP,PRF,PKAP,
!    2             PCP5,PRF5)


!     ------------------------------------------------------------------

!*       3.       STORE THE GRADIENT IN GOM. TABLES BY OVERWRITING THEM
!                 -----------------------------------------------------

 3    CONTINUE
!OCL NOVREC
!OCL NOALIAS
      DO  JOBS = 1,MLNSET(KSET)
        IABNOB = MABNOB(JOBS,KSET)
        IPOSM = MAPOMM(IABNOB)

        IF(IOBSTYPE.EQ.NSCATT) THEN
          GSCTS (IPOSM)=PTS(JOBS)
          ECVEGE(IABNOB)=PVEG(JOBS)
        ELSE
          GOSTS (IPOSM)=PTS(JOBS)
          GOSWS (IPOSM)=PWS(JOBS)/1000.
          ECVEGE(IABNOB)=PVEG(JOBS)
          GOSWL (IPOSM)=PWL(JOBS)/2000.
          GOSSN (IPOSM)=PSN(JOBS)/1000.
          GOSZ0 (IPOSM)=PZ0(JOBS)/RG
        ENDIF

      ENDDO
!*
!     ------------------------------------------------------------------

!        4.       RETURN
!                 ------

      RETURN
      END SUBROUTINE PREINTSAD
