      SUBROUTINE BGOBS(CDCONF,KLEN,KSAT,KCH,KNRCH
     &                ,POROG5,PLS5,PTS5,PWS5,PSN5,PZ05,PVEG5
     &                ,PUF ,PVF ,PTF ,PQF ,PO3F ,PSP
     &                ,PUF5,PVF5,PTF5,PQF5,PO3F5,PSP5
     &                ,PUPP,PVPP,PTPP,PQPP,PO3PP
     &                ,PRADM,PZPP,PTCW,PTO3,PRH2M,PU10M,PV10M,PT2M)

!**** *BGOBS* - COMPUTATION OF OBS EQUIVALENTS OF BG ERRORS

!     PURPOSE.
!     -------
!     COMPUTE THE RADIANCES FROM THE MODEL VARIABLES
!     ON THE MODEL GRID

!**   INTERFACE.
!**   ---------
!**   *CALL* * BGOBS()*  (FROM VEC2GP)

!**   EXTERNALS
!     ---------
!    ( ) PREINT: ROUTINES TO PREPARE POSTPROCESSING.
!    ( ) PPOBSATL: POSTPROCESSING ROUTINES
!    ( ) RADTRTL: INTERFACE ROUTINE TO THE TOVS RADIANCE COMPUTATION

!     AUTHOR: Erik Andersson (based on TOVCLRTL)
!     DATE  : 98-05-19

!     MODIFICATIONS
!     -------------
!     N.Nnnnnnnnn xx/xx/xx - 

!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,NPPM     ,NPROMA   ,LSPO3
      USE YOMDIMO  , ONLY : NLSAT    ,NMXTCHU
      USE YOMCMA   , ONLY : NMXNVO
      USE YOMCST   , ONLY : RPI      ,RG
      USE YOMLUN   , ONLY : NULERR   ,NULOUT
      USE YOMCOCTP , ONLY : NTEMP    ,NSATEM   ,NSYNOP   ,NGTHRB
      USE YOMOBSET , ONLY : MLNSET   ,MTYPOB
      USE YOMTVRAD , ONLY : RADPRE   ,O3CLRT   ,MID_LIST ,MIDDIM,
     &            TVTSBGE_LAND,TVTSBGE_SEA,TVTSBGE_ICE
      USE YOMANCS  , ONLY : RMDI
      USE YOMDYN   , ONLY : NLOSP
      USE YOEVDF   , ONLY : RTFREEZ

      IMPLICIT NONE

!   LOCAL ARRAYS FOR LATITUDE,LONGITUDE,TIME,CHANNEL NUMBERS.
      REAL, DIMENSION(NPROMA) ::
     &      ZLASAT,ZLOSAT,ZANGL,ZORSAT
      INTEGER, DIMENSION(NPROMA) ::
     &         ITIMOB

!   ARRAYS DESCRIBING THE CONSTANT SURFACE FIELDS...
      REAL, DIMENSION(NPROMA) ::
     &      ZOROG5     ,ZAL5
     &     ,ZOROG ,ZLS ,ZAL

!   ARRAYS DESCRIBING THE PHYSICAL SURFACE FIELDS
      REAL, DIMENSION(NPROMA) ::
     &      ZSN5,ZWS5     ,ZOZON5,ZCLDP5,ZCLDA5      ,ZWL5
     &     ,ZSN ,ZWS ,ZTS ,ZOZON ,ZCLDP ,ZCLDA ,ZVEG ,ZWL 
     &     ,ZTSTAR5,ZT05,ZPS5,ZZ05
     &     ,ZTSTAR ,ZT0 ,ZPS ,ZZ0
      REAL, DIMENSION(NPROMA,NMXTCHU) :: ZEM5,ZEM,ZRCH

!   ZUF5   :   MODEL U-COMPONENT
!   ZVF5   :   MODEL V-COMPONENT
!   ZUF,ZVF:   CORRESPONDING PERTURBATIONS
!   ZQN5   :   ZQF5 WITHOUT NEGATIVE VALUES

      REAL, DIMENSION(NPROMA,0:NFLEVG) ::
     &      ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,ZQN5
      REAL, DIMENSION(NPROMA,NFLEVG) ::
     &      ZUF ,ZVF ,ZTF ,ZQF ,ZO3F ,ZQN
      REAL, DIMENSION(NPROMA,NFLEVG) ::
     &      ZRF5,ZCP5,ZKAP5
     &     ,ZRF ,ZCP ,ZKAP

!   Z...5  :   VARIABLES FOR TRAJECTORIES
!   ZPRESH5:   HALF LEVEL PRESSURE VALUES AT OBS POINTS
!   ZPRESF5:   FULL ...............................................
!   ZGEOPH5:   HALF LEVEL GEOPOTENTIAL VALUES AT OBS POINTS OF
!   ZGEOPF5:   FULL ...............................................
!   ZPXP5  :   INTERMEDIATE VARIABLES (SEE PPINIT)
!   ZPXPD5 :   .... ...............................

      REAL, DIMENSION(NPROMA,0:NFLEVG) ::
     &      ZPRESH5,ZGEOPH5
     &     ,ZPRESH ,ZGEOPH
      REAL, DIMENSION(NPROMA,NFLEVG) ::
     &      ZPRESF5,ZGEOPF5
     &     ,ZPRESF ,ZGEOPF
      REAL, DIMENSION(NPROMA,0:NFLEVG,NPPM) ::
     &      ZPXP5,ZPXPD5,ZPXZ5,ZPXZD5
     &     ,ZPXP ,ZPXPD ,ZPXZ ,ZPXZD
      REAL, DIMENSION(NPROMA,NFLEVG) ::
     &      ZALPH5,ZLNPR5,ZDELP5,ZRDELP5,ZRTGR5,ZRPRE5,ZRPP5
     &     ,ZALPH ,ZLNPR ,ZDELP ,ZRDELP ,ZRTGR ,ZRPRE ,ZRPP

      REAL, DIMENSION(NPROMA) ::
     &      ZCPTGZ5,ZWET5,ZQS5,ZCPTS5,ZRI5
     &     ,ZCPTGZ ,ZWET ,ZQS ,ZCPTS ,ZRI
     &     ,ZBN5,ZBM5,ZBH5
     &     ,ZBN ,ZBM ,ZBH
      REAL, DIMENSION(NPROMA,2) ::
     &      ZES5
     &     ,ZES
      REAL, DIMENSION(NPROMA,NFLEVG) ::
     &      ZAPHI5
     &     ,ZAPHI

!   COUNTERS AND "OBSERVED PRESSURES"
      INTEGER, DIMENSION(NPROMA) ::
     &         ICOUNTR,ICOUNTX

!   ZPRES: PRESSURE VALUES OF THE TOVS RAD TR MODEL FOR EACH TOVS.
!   ZTPP5: TEMPERATURE VERTICALLY INTERPOLATED TO THE TOVS LEVELS.
!   ZQPP5: HUMIDITY PARAMETER VERT. POSTPROCESSED TO THE TOVS LEVELS.
!   ZO3PP5: OZON PARAMETER VERT. POSTPROCESSED TO THE TOVS LEVELS.
!   ZTPP, ZQPP AND ZO3PP: PERTURBATION ARRAYS
!   ZT2M5 AND ZQ2M5: 2M TEMPERATURE AND RH.
!   ZT2M AND ZQ2M: PERTURBATION ARRAYS
      REAL, DIMENSION(NPROMA,NMXNVO) ::
     &      ZPRES
     &                 ,ZTPP5,ZQPP5,ZO3PP5
     &     ,ZUPP,ZVPP,ZTPP,ZRHPP,ZPWCPP,ZQPP,ZZPP,ZO3PP,ZTO3PP
      REAL, DIMENSION(NPROMA) ::
     &      ZT2M5,ZQ2M5,ZRH2M5
     &     ,ZT2M ,ZQ2M

!   PRADM : MODEL RADIANCES FOR EACH CHANNEL AND EACH GRID POINT.
      CHARACTER*1, INTENT(IN) :: CDCONF
      INTEGER, INTENT(IN) :: KLEN,KSAT,KNRCH
      INTEGER, INTENT(IN) :: KCH(NMXTCHU)
      REAL, INTENT(OUT), DIMENSION(NPROMA,NMXTCHU) :: PRADM
      REAL, INTENT(OUT), DIMENSION(NPROMA,NFLEVG)  ::
     &      PZPP,PUPP,PVPP,PTPP,PQPP,PO3PP
      REAL, INTENT(OUT), DIMENSION(NPROMA)         ::
     &      PTCW,PRH2M,PU10M,PV10M,PT2M,PTO3
      REAL, INTENT(IN),  DIMENSION(NPROMA,NFLEVG)  ::
     &      PUF5,PVF5,PTF5,PQF5,PO3F5
     &     ,PUF ,PVF ,PTF ,PQF, PO3F
      REAL, INTENT(IN),  DIMENSION(NPROMA) ::
     &       PSP,PSP5,PLS5,PTS5,PWS5,PSN5,PZ05,PVEG5,POROG5

      INTEGER IOBS,INLAMTOP,ISETDUM,ICOEF
      INTEGER JLEV,J,JCH
      REAL ZBID,ZPSINFL,ZDP5,ZA5,ZA,ZDP,ZDUM
     &    ,ZTTOP,ZFAC,ZEM_LAND,ZEM_ICE,ZEM_SEA

!     ------------------------------------------------------------------

!*       1. PREPARATION OF THE LOGISTIC PARAMETERS
!           --------------------------------------

!           1.2   Stratosphere and surface T do not contribute
!                 to the eigenvalues of the Hessian.
      IF (CDCONF.EQ.'A') THEN
        ZFAC = 1.0
      ELSE
        ZFAC = 0.0
      ENDIF

!           1.4   LAT, LONG, TIME, VIEW ANGLE, OROGRAPHY

      ZDUM=1.
      DO J = 1,KLEN
        ZLASAT(J) = ZDUM
        ZLOSAT(J) = ZDUM
        ITIMOB(J) = 0
        ZANGL(J) = 0.0
        ZORSAT(J) = RMDI
      ENDDO
 
!     ------------------------------------------------------------------

!*       2. PREPARE MODEL DATA
!           ------------------

!*          2.1   UPPER AIR DATA
! Note that dimensions differ between ZTF5 and PTF5, etc.
! Perturbation arrays are copied, because they may be modified locally
! like PQF is modified in QNEGLIMTL, for example.

      DO JLEV = 1,NFLEVG
        DO J = 1,KLEN
          ZUF5(J,JLEV)=PUF5(J,JLEV)
          ZVF5(J,JLEV)=PVF5(J,JLEV)
          ZTF5(J,JLEV)=PTF5(J,JLEV)
          ZQF5(J,JLEV)=PQF5(J,JLEV)
          ZUF (J,JLEV)=PUF (J,JLEV)
          ZVF (J,JLEV)=PVF (J,JLEV)
          ZTF (J,JLEV)=PTF (J,JLEV)
          ZQF (J,JLEV)=PQF (J,JLEV)
          IF(LSPO3) THEN
            ZO3F5(J,JLEV)=PO3F5(J,JLEV)
            ZO3F (J,JLEV)=PO3F (J,JLEV)
          ENDIF
        ENDDO
      ENDDO

!*          2.2   SURFACE DATA, AND ABOVE MODEL TOP, AND PS
! Note that the 5-arrays above the model top normally are set by calling
! PPOBSA. We save some cpu-time here by setting them equal to model top.

      DO J = 1,KLEN
        ZUF5(J,0)=PUF5(J,1)
        ZVF5(J,0)=PVF5(J,1)
        ZTF5(J,0)=PTF5(J,1)
        ZQF5(J,0)=PQF5(J,1)
        IF(LSPO3)  ZO3F5(J,0)=PO3F5(J,1)

        ZLS(J)  = 0.
        ZAL5(J) = 0.
        ZAL(J)  = 0.
        ZTS(J)  = 0.                   !Re-set for TOVS below.
        ZWS5(J) = PWS5(J)/1000.
        ZWS(J)  = 0.
        ZVEG(J) = 0.
        ZWL5(J) = 1./2000.
        ZWL(J)  = 0.
        ZSN5(J) = PSN5(J)/1000.
        ZSN(J)  = 0.
        ZZ05(J) = PZ05(J)/RG
        ZZ0(J)  = 0.
        ZOROG5(J)=POROG5(J)
        ZOROG(J)= 0.

        ZPRESH5(J,NFLEVG)=PSP5(J)
        ZPRESH(J,NFLEVG)=PSP(J)
        IF(NLOSP.NE.1) THEN
          ZPRESH5(J,NFLEVG) = EXP(ZPRESH5(J,NFLEVG))
          ZPRESH(J,NFLEVG)  = ZPRESH5(J,NFLEVG)*ZPRESH(J,NFLEVG)
        ENDIF
      ENDDO

!*          2.3   INTERPOLATION PREPARATION 

      ISETDUM=1
      MLNSET(ISETDUM)=KLEN
      MTYPOB(ISETDUM)=NTEMP
      CALL PREINT(NPROMA,-1*ISETDUM,
     &            ZOROG5,
     &            ZPRESH5,ZPRESF5,ZGEOPH5,ZGEOPF5,
     &            ZPXP5,ZPXPD5,ZPXZ5,ZPXZD5,ZCP5,ZRF5,ZKAP5,
     &            ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,
     &            ZTSTAR5,ZT05,
     &            ZDELP5,ZRDELP5,ZLNPR5,ZALPH5,ZRTGR5,
     &            ZRPRE5,ZRPP5)
      CALL PREINTTL(NPROMA,-1*ISETDUM,
     &              ZOROG5,
     &              ZPRESH,ZPRESF,ZGEOPH,ZGEOPF,
     &              ZPXP,ZPXPD,ZPXZ,ZPXZD,ZCP,ZRF,ZKAP,
     &              ZUF,ZVF,ZTF,ZQF,ZO3F,
     &              ZTSTAR,ZT0,
     &              ZDELP,ZRDELP,ZLNPR,ZALPH,ZRTGR,
     &              ZRPRE,ZRPP,
     &              ZPRESH5,ZPRESF5,ZGEOPH5,ZGEOPF5,
     &              ZPXP5,ZPXPD5,ZPXZ5,ZPXZD5,ZCP5,ZRF5,ZKAP5,
     &              ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,
     &              ZTSTAR5,ZT05,
     &              ZDELP5,ZRDELP5,ZLNPR5,ZALPH5,ZRTGR5,
     &              ZRPRE5,ZRPP5)
      MTYPOB(ISETDUM)=NSYNOP
      CALL PREINTS(NPROMA,-1*ISETDUM,
     &             ZPRESH5,ZPRESF5,
     &             ZUF5,ZVF5,ZTF5,ZQF5,ZQN5,PTS5,
     &             ZCP5,ZRF5,ZKAP5,
     &             ZWS5,PVEG5,ZWL5,ZSN5,PLS5,ZZ05,
     &             ZES5,ZCPTGZ5,ZWET5,ZQS5,ZCPTS5,ZAPHI5,
     &             ZRI5,ZBN5,ZBM5,ZBH5,
     &             ZLNPR5,ZALPH5)
      CALL PREINTSTL(NPROMA,-1*ISETDUM,
     &               ZPRESH,ZPRESF,
     &               ZUF,ZVF,ZTF,ZQF,ZQN,ZTS,
     &               ZCP,ZRF,ZKAP,
     &               ZWS,ZVEG,ZWL,ZSN,ZLS,ZZ0,
     &               ZES,ZCPTGZ,ZWET,ZQS,ZCPTS,ZAPHI,
     &               ZRI,ZBN,ZBM,ZBH,
     &               ZLNPR,ZALPH,
     &               ZPRESH5,ZPRESF5,
     &               ZUF5,ZVF5,ZTF5,ZQF5,ZQN5,PTS5,
     &               ZCP5,ZRF5,ZKAP5,
     &               ZWS5,PVEG5,ZWL5,ZSN5,PLS5,ZZ05,
     &               ZES5,ZCPTGZ5,ZWET5,ZQS5,ZCPTS5,ZAPHI5,
     &               ZRI5,ZBN5,ZBM5,ZBH5,
     &               ZLNPR5,ZALPH5)

!     ------------------------------------------------------------------

!*       3. OBSERVATION OPERATORS
!           ---------------------

      IF(NFLEVG.GT.NMXNVO) THEN
        WRITE(NULERR,*) ' NFLEVG: ',NFLEVG,' NMXNVO: ',NMXNVO
        CALL ABOR1('BGOBS: INCORRECT DIMENSION, NFLEVG>NMXNVO')
      ENDIF

!*          3.1   UpperAir. 'BG1' means Z, U, V, T, Q, O3, PWC and TO3
!                 RH is not done for the moment.

      MTYPOB(ISETDUM)=NTEMP
      ZPRES(1:KLEN,1:NFLEVG) = ZPRESF5(1:KLEN,1:NFLEVG)
      ICOUNTX(1:KLEN)=NFLEVG
      CALL PPOBSATL(NPROMA,'BG1',ISETDUM,ICOUNTX,ZPRES,
     &              ZOROG5,
     &              ZPRESH,ZPRESF,ZPXP,ZPXPD,
     &              ZUF,ZVF,ZTF,ZQF,ZO3F,
     &              ZTSTAR,ZT0,ZLNPR,ZALPH,
     &              ZUPP,ZVPP,ZTPP,ZRHPP,ZPWCPP,ZQPP,ZZPP,ZO3PP,ZTO3PP,
     &              ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,
     &              ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,
     &              ZTSTAR5,ZT05,ZLNPR5,ZALPH5)
      DO JLEV=1,NFLEVG
        DO J=1,KLEN
          PUPP(J,JLEV)=ZUPP(J,JLEV)
          PVPP(J,JLEV)=ZVPP(J,JLEV)
          PTPP(J,JLEV)=ZTPP(J,JLEV)
          PQPP(J,JLEV)=ZQPP(J,JLEV)
          PZPP(J,JLEV)=ZZPP(J,JLEV)
          IF(LSPO3) PO3PP(J,JLEV)=ZO3PP(J,JLEV)
        ENDDO
      ENDDO
      PTCW(1:KLEN)=ZPWCPP(1:KLEN,NFLEVG)
      IF(LSPO3) PTO3(1:KLEN)=ZTO3PP(1:KLEN,NFLEVG)

!*          3.2   Surface. 'BG1' means H2, T2 and U10.
      MTYPOB(ISETDUM)=NSYNOP
      ICOUNTX(1:KLEN)=1
      CALL PPOBSAS(NPROMA,'H2',ISETDUM,ICOUNTX,ZBID,
     &             ZPRESH5,ZPRESF5,ZUF5,ZVF5,ZTF5,ZQN5,
     &             ZCPTGZ5,ZCPTS5,ZAPHI5,ZES5,
     &             ZRI5,ZBN5,ZBM5,ZBH5,
     &             ZRH2M5,ZBID,ZBID,ZBID)
      CALL PPOBSASTL(NPROMA,'BG1',ISETDUM,ICOUNTX,ZBID,
     &               ZPRESH,ZPRESF,ZUF,ZVF,ZTF,ZQN,
     &               ZCPTGZ,ZCPTS,ZAPHI,ZES,
     &               ZRI,ZBN,ZBM,ZBH,
     &               PRH2M,PU10M,PV10M,PT2M,
     &               ZPRESH5,ZPRESF5,ZUF5,ZVF5,ZTF5,ZQN5,
     &               ZCPTGZ5,ZCPTS5,ZAPHI5,ZES5,
     &               ZRI5,ZBN5,ZBM5,ZBH5,ZRH2M5)

!     ------------------------------------------------------------------

!*       4. RADIANCES
!           ---------

      MTYPOB(ISETDUM)=NSATEM
 
!           4.1   COPE WITH Q NEGATIVE

      CALL QNEGLIMTL(ZQF(1,1),ZQF5(1,1)
     &              ,1,NPROMA,1,NFLEVG,1,KLEN,1,NFLEVG)
      CALL QNEGLIM(ZQF5(1,1),1,NPROMA,1,NFLEVG,1,KLEN,1,NFLEVG)

!*          4.2   PREPARE THE ARRAY CONTAINING THE PRESSURE LEVELS TO
!*                INTERPOLATE TO. STRAIGHT COPY OF VALUES SET UP IN
!*                RADPRE.
!*                REMEMBER WHICH LEVELS ARE ABOVE MODEL TOP

      IF(NLSAT.GT.NMXNVO) THEN
        WRITE(NULERR,*) ' NLSAT: ',NLSAT,' NMXNVO: ',NMXNVO
        CALL ABOR1('BGOBS: INCORRECT DIMENSION, NLSAT>NMXNVO')
      ENDIF
      IOBS=1
      INLAMTOP=0
      DO JLEV = 1,NLSAT
        IF(RADPRE(JLEV).LT.ZPRESF5(IOBS,1)) INLAMTOP=JLEV
        ZPRES(1:KLEN,JLEV) = RADPRE(JLEV)
      ENDDO

!*          4.3   PERFORM THE INTERPOLATION OF TEMPERATURE FROM THE
!*                NFLEVG MODEL LEVELS TO THE NLSAT SATELLITE LEVELS.
!*                'TV1' means T, Q and O3.

      ICOUNTX(1:KLEN)=NLSAT
      CALL PPOBSA(NPROMA,'TV1',ISETDUM,ICOUNTX,ZPRES,
     &            ZOROG5,
     &            ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,
     &            ZBID,ZBID,ZTF5,ZQF5,ZO3F5,
     &            ZTSTAR5,ZT05,ZLNPR5,ZALPH5,
     &            ZBID,ZBID,ZTPP5,ZBID,ZBID,ZQPP5,ZBID,ZO3PP5,ZBID)
      CALL PPOBSATL(NPROMA,'TV1',ISETDUM,ICOUNTX,ZPRES,
     &              ZOROG5,
     &              ZPRESH,ZPRESF,ZPXP,ZPXPD,
     &              ZBID,ZBID,ZTF,ZQF,ZO3F,
     &              ZTSTAR,ZT0,ZLNPR,ZALPH,
     &              ZBID,ZBID,ZTPP,ZBID,ZBID,ZQPP,ZBID,ZO3PP,ZBID,
     &              ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,
     &              ZBID,ZBID,ZTF5,ZQF5,ZO3F5,
     &              ZTSTAR5,ZT05,ZLNPR5,ZALPH5)

      IF(.NOT.LSPO3) THEN
        DO JLEV = 1,NLSAT
          DO J = 1,KLEN
            ZO3PP5(J,JLEV)=O3CLRT(JLEV)
            ZO3PP (J,JLEV)=0.
          ENDDO
        ENDDO
      ENDIF

!*          4.6   PERFORM THE POST-PROCESSING OF 2M TEMPERATURE AND HUMIDITY.
!                 WHILE WAITING FOR A MORE POWERFUL PHYSICS:
!                 A)  T2M IS TAKEN EQUAL TO T(NFLEVG): LOWEST MODEL LEVEL,
!                 B) HU2M IS TAKEN EQUAL TO HU(NLSAT): LOWEST TOVS LEVEL.

      DO J = 1,KLEN
        ZT2M5(J) = ZTF5(J,NFLEVG)
        ZT2M (J) = ZTF (J,NFLEVG)
        ZQ2M5(J) = ZQPP5(J,NLSAT)
        ZQ2M (J) = ZQPP (J,NLSAT)
      ENDDO

!*          4.7   FIND OUT PRESSURE AT THE 'STATION HEIGHT' OF EACH
!                 TOVS LOCATION.

      ZPS5(1:KLEN)=ZPRESH5(1:KLEN,NFLEVG)
      ZPS (1:KLEN)=ZPRESH (1:KLEN,NFLEVG)

!*          4.8   IF ANY OF THE 40 LEVELS ARE WITHIN 20 MBAR OF THE
!                 SURFACE, ADD A CORRECTION TO THE TEMPERATURE AT THAT
!                 LEVEL TO MAKE SURE THAT THE LEVEL TEMPERATURE
!                 APPROACHES (SINUOUSLY) THE NEAR-SURFACE (2M)
!                 TEMPERATURE AS SURFACE PRESSURE APPROACHES THAT LEVEL
!                 PRESSURE. DO THE SAME FOR HUMIDITY.
!                 DEFINE DOMAINE (ZPSINFL) IN WICH PS HAS AN INFLUENCE
!                 ON LEVEL TEMP. LINEAR WEIGHT (ZA5) IS A FUNCTION OF
!                 PS (AND P)

      ZPSINFL=2000.
      DO JLEV = 1,NLSAT
        DO J = 1,KLEN
          ZDP5=ZPS5(J)-ZPRES(J,JLEV)
          ZDP =ZPS (J)
          IF(ABS(ZDP5).LT.ZPSINFL) THEN
            ZA5=0.5*(1.+SIN(RPI/ZPSINFL*(ZDP5-ZPSINFL*0.5)))
            ZA =0.5*COS(RPI/ZPSINFL*(ZDP5-ZPSINFL*0.5))
     &         *(RPI/ZPSINFL)*ZDP
            IF(ZA5.LE.0.0001) ZA=0.
            ZA5=MAX(ZA5,0.0001)
            ZTPP (J,JLEV)=ZA5*ZTPP (J,JLEV)+ZA*ZTPP5(J,JLEV)
     &                      +(1.-ZA5)*ZT2M(J)-ZA*ZT2M5(J)
            ZTPP5(J,JLEV)=ZA5*ZTPP5(J,JLEV)
     &                       +(1.-ZA5)*ZT2M5(J)
            ZQPP (J,JLEV)=ZA5*ZQPP (J,JLEV)+ZA*ZQPP5(J,JLEV)
     &                       +(1.-ZA5)*ZQ2M (J) - ZA*ZQ2M5(J) 
            ZQPP5(J,JLEV)=ZA5*ZQPP5(J,JLEV)
     &                       +(1.-ZA5)*ZQ2M5(J)
          ENDIF
        ENDDO
      ENDDO

!           4.9   CHANNEL NUMBERS

      ICOUNTR(1:KLEN)=KNRCH
      DO JCH=1,KNRCH
        ZRCH(1:KLEN,JCH)=KCH(JCH)
      ENDDO

!           4.10  ABOVE MODEL TOP, PUT CONSTANT TEMPERATURE
!                 ASSIGN PERTURBATION FOR TS-LAND+SEA+ICE,T-TOP

      ZTTOP=ZFAC*5.

      DO JLEV = 1,INLAMTOP
        DO J = 1,KLEN
          ZTPP5(J,JLEV)=ZTPP5(J,INLAMTOP+1)
          ZTPP (J,JLEV)=ZTPP (J,INLAMTOP+1)*ZTTOP
        ENDDO
      ENDDO

      CALL GASDEV(ZTS,KLEN)
      ZEM_LAND=1.0
      ZEM_ICE=0.9
      ZEM_SEA=0.6
      DO J = 1,KLEN
        IF(PTS5(J).LT.RTFREEZ) THEN
          ZTS(J)=ZFAC*ZTS(J)*TVTSBGE_ICE
          ZEM5(J,:) = ZEM_ICE
        ELSE
          ZTS(J)=ZFAC*ZTS(J)
     &          *(TVTSBGE_SEA+PLS5(J)*(TVTSBGE_LAND-TVTSBGE_SEA))
          ZEM5(J,:) = ZEM_SEA+PLS5(J)*(ZEM_LAND-ZEM_SEA)
        ENDIF
        ZCLDP5(J) = 500.   ! Should be in Pa?
        ZCLDA5(J) = 0.
        ZOZON5(J) = 347.
        ZEM(J,:)  = 0.
        ZCLDP(J)  = 0.
        ZCLDA(J)  = 0.
        ZOZON(J)  = 0.
      ENDDO

!           4.11  CALL RTTOV CODE

      DO J=1,MIDDIM
        IF(MID_LIST(J,2).EQ.205 .AND. MID_LIST(J,3).EQ.NGTHRB) THEN
          ICOEF=MID_LIST(J,4)
        ENDIF
      ENDDO
      WRITE(NULOUT,*) ' BGOBS calling RADTRTL, with ICOEF= ',ICOEF
      CALL RADTRTL(ZLASAT,ZLOSAT,ZANGL,ITIMOB,
     &           ICOEF,ICOUNTR,ZRCH,
     &           NPROMA,KLEN,
     &           ZTPP ,ZQPP ,ZO3PP ,ZPS, ZTS ,ZOROG ,ZLS,
     &           ZAL,ZSN,ZWS,ZT2M ,ZQ2M ,
     &           ZEM,ZOZON,ZCLDP,ZCLDA,
     &           ZTPP5,ZQPP5,ZO3PP5,ZPS5,PTS5,ZOROG5,PLS5,
     &           ZAL5,ZSN5,ZWS5,ZT2M5,ZQ2M5,
     &           ZEM5,ZOZON5,ZCLDP5,ZCLDA5,
     &           PRADM)

!*       9.  RETURN

      RETURN
      END SUBROUTINE BGOBS
