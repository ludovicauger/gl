      SUBROUTINE TOVCLRTL(KSET,PFJO)

!**** *TOVCLRTL* - TL OBS OPERATOR ROUTINE FOR TOVS CLEAR RADIANCES

!     PURPOSE.
!     -------
!     COMPUTE THE RADIANCES FROM THE MODEL VARIABLES, THEN
!     THE COST FUNCTION IN THE RADIANCE SPACE, AND EVENTUALLY
!     (FINALEMENT) THE GRAD OF THE COST FUNCTION WITH RESPECT
!     TO MODEL VARIABLES AT OBS POINTS.

!**   INTERFACE.
!**   ---------
!**   *CALL* * TOVCLTL(KSET,PFJO)*  (FROM TASKOB)
!**         KSET: TOVS SET NUMBER
!**         PFJO: LOCAL COST FUNCTION ARRAY (ONE PER TASK).
!**         THE COMMON YOMOBA IS AN IMPLICIT INPUT OF OBSV BECAUSE
!**         IT CONTAINS ALL THE OBSERVATIONS.
!**         THE COMMON YOMMVO IS ANOTHER IMPORTANT IMPLICIT INPUT OF
!**         OBSV, AS IT CONTAINS THE MODEL VAR AT TOVS POINTS (WHICH ARE
!**         OVERWRITTEN BY THE GRADIENTS (IMPLICIT OUTPUT).

!**   EXTERNALS
!     ---------
!    ( ) GPPRE,CTSTAR,PPINIT,PPFLEV, PREINTC: ROUTINES TO PREPARE
!        POSTPROCESSING.
!    ( ) PPOBSA, PPOBSAA: POSTPROCESSING ROUTINES
!    ( ) RADTRTL: INTERFACE ROUTINE TO THE TOVS RADIANCE COMPUTATION
!    ( ) DEPART: Calculate obs minus model departure
!    ( ) SETQCCMA: Write to CMA QC and O-1 info
!    ( ) PRTQC: Print VarQC Info

!     AUTHOR: Mike Fisher (based on TOVCLR)
!     DATE  : 95-04-27

!     MODIFICATIONS
!     -------------
!     H. Jarvinen 95/09/15 - New CMA- file format
!     Mike Fisher 96/03/13 - use QNEGLIM to limit negative humidities
!     Mike Fisher 96/05/30 - remove unnecessary call to RADTR
!     L. Isaksen  96/02/20 - NFLEV --> NFLEVG
!     E.Andersson 96/06/03 - Use DEPART and SETQCCMA subroutines
!     E.Andersson 96/06/26 - VarQC for TOVS
!     E.Andersson 96/10/15 - Manage TOVS usage through black list
!     R. Saunders 97/08/11 - Make Surface emissivity, cloud and ozone 
!                            variables in control vector
!     E.Andersson 97/08/05 - Use PREINT and PPOBSA
!     E.Andersson 97/11/17 - GOM-variables more flexible. Add O3.
!     R.Saunders  98/08/15 - Modified for RTTOV5 interface
!     E.Andersson 98/07/06 - TOVS control variable
!     A. McNally  98/11/11 - TOVS level-1c radiances

!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,NPPM
      USE YOMDIMO  , ONLY : NMXSOBT  ,NMXAREA  ,NMXLEN   ,NLSAT    ,
     &            NMXTCH   ,NMXTCHU
      USE YOMCMA   , ONLY : NMXNVO   ,NMXVAR   ,NMXOTP   ,NO1DVVA
      USE YOMCST   , ONLY : RPI      ,RG
      USE YOMSTA   , ONLY : RDTDZ1
      USE YOMLUN   , ONLY : NULERR   ,NULOUT
      USE YOMLUN   , ONLY : NULERR   ,NULOUT
      USE YOMCT0   , ONLY : LOBSREF
      USE YOMCOSJO , ONLY : NVAR     ,NITERQC  ,LVARQCG  ,LVARQC
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT   ,MAPOMM
      USE YOMCOCTP , ONLY : NSATEM   ,NSSMI    ,NGTHRB   ,NGTHR1   ,
     &            NGTHR2
      USE YOMCMHDR , ONLY : NCMFHL   ,NCMRLN   ,NCMOCH   ,NCMDAT   ,
     &            NCMETM   ,NCMLAT   ,NCMLON   ,NCMALT   ,NRETTBP  ,
     &            NRETTOC  ,NARETBP  ,NARETOC  ,NCM11DS  ,NCM1DAST ,
     &            NCM1DAME ,NCM1DATO ,NCM1DACP ,NCM1DACA ,NCM11DL  ,
     &            NCM1DVT2 ,NCMFHL   ,NCMSLC   ,
     &            NCMFOVA  ,NCMSSIA  ,NCMSAZA  ,NCM1BCP14A
      USE YOMCMBDY , ONLY : NCMPER
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMCTOBS , ONLY : ECALBE   ,ECLSMA
      USE YOMMVO   , ONLY : GSSTS    ,GSSWS    ,GSSSN    ,GSSTS5   ,
     &            GSSWS5   ,GSSSN5   ,LGSMO3
      USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,MABNOB
      USE YOMTVRAD , ONLY : RADPRE   ,MNRCH    ,MCHNUM   ,O3CLRT   ,
     &            MID_LIST ,TOVSCVX  ,TOVSCVX5
      USE YOMVAR   , ONLY : NITER    ,NITER4D  ,LTOVSCV
      USE YOMANCS  , ONLY : RMDI     ,RDEGREES

      IMPLICIT NONE

      REAL PFJO(2,NMXOTP,NMXSOBT,NMXVAR,NMXAREA)

!   LOCAL ARRAYS FOR LATITUDE,LONGITUDE,TIME,CHANNEL NUMBERS.
      REAL, DIMENSION(NMXLEN) ::
     &      ZLASAT,ZLOSAT,ZANG1,ZANG2,ZORSAT,ZORDIF
      INTEGER, DIMENSION(NMXLEN) ::
     &         IDATOB,ITIMOB,ISSIOB,IFOVOB
      INTEGER ICH(NMXTCHU)

!   ARRAYS DESCRIBING THE CONSTANT SURFACE FIELDS...
      REAL, DIMENSION(NMXLEN) ::
     &      ZOROG5,ZLS5,ZAL5
     &     ,ZOROG ,ZLS ,ZAL

!   ARRAYS DESCRIBING THE PHYSICAL SURFACE FIELDS
      REAL, DIMENSION(NMXLEN) ::
     &      ZSN5,ZWS5,ZTS5,ZOZON5,ZCLDP5,ZCLDA5
     &     ,ZSN ,ZWS ,ZTS ,ZOZON ,ZCLDP ,ZCLDA
     &     ,ZTSTAR5,ZT05,ZPS5
     &     ,ZTSTAR ,ZT0 ,ZPS

!   ZUF5   :   MODEL U-COMPONENT
!   ZVF5   :   MODEL V-COMPONENT
!   ZTF5   :   MODEL TEMPERATURE
!   ZQF5   :   MODEL SPECIFIC HUMIDITY
!   ZO3F5  :   MODEL OZON
!   ZCLWF5 :   MODEL CLW............................
!   ZCIWF5 :   MODEL CIW............................
!   ZCCF5  :   MODEL CC.............................
!   ZUF,ZVF,ZTF,ZQF,ZCLWF, ZCIWF AND ZCCF: CORRESPONDING PERTURBATIONS

      REAL, DIMENSION(NMXLEN,0:NFLEVG) ::
     &      ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,ZCLWF5,ZCIWF5,ZCCF5
      REAL, DIMENSION(NMXLEN,NFLEVG) ::
     &      ZUF ,ZVF ,ZTF ,ZQF ,ZO3F ,ZCLWF ,ZCIWF ,ZCCF
      REAL, DIMENSION(NMXLEN,NFLEVG) ::
     &      ZRF5,ZCP5,ZKAP5
     &     ,ZRF ,ZCP ,ZKAP

!   Z...5  :   VARIABLES FOR TRAJECTORIES
!   ZPRESH5:   HALF LEVEL PRESSURE VALUES AT OBS POINTS OF SET KSET
!   ZPRESF5:   FULL ...............................................
!   ZGEOPH5:   HALF LEVEL GEOPOTENTIAL VALUES AT OBS POINTS OF SET KSET
!   ZGEOPF5:   FULL ...............................................
!   ZPXP5  :   INTERMEDIATE VARIABLES (SEE PPINIT)
!   ZPXPD5 :   .... ...............................

      REAL, DIMENSION(NMXLEN,0:NFLEVG) ::
     &      ZPRESH5,ZGEOPH5
     &     ,ZPRESH ,ZGEOPH
      REAL, DIMENSION(NMXLEN,NFLEVG) ::
     &      ZPRESF5,ZGEOPF5
     &     ,ZPRESF ,ZGEOPF
      REAL, DIMENSION(NMXLEN,0:NFLEVG,NPPM) ::
     &      ZPXP5,ZPXPD5,ZPXZ5,ZPXZD5
     &     ,ZPXP ,ZPXPD ,ZPXZ ,ZPXZD
      REAL, DIMENSION(NMXLEN,NFLEVG) ::
     &      ZALPH5,ZLNPR5,ZDELP5,ZRDELP5,ZRTGR5,ZRPRE5,ZRPP5
     &     ,ZALPH ,ZLNPR ,ZDELP ,ZRDELP ,ZRTGR ,ZRPRE ,ZRPP

!   COUNTERS AND "OBSERVED PRESSURES"
      INTEGER, DIMENSION(NMXLEN) ::
     &         ICOUNTTC,ICOUNTR,ICOUNTX
      REAL ZRCH(NMXLEN,NMXTCH)
      REAL ZEM5(NMXLEN,NMXTCH),ZEM(NMXLEN,NMXTCH)
      REAL ZPPC(NMXLEN,NMXNVO)

!   ZPRES: PRESSURE VALUES OF THE TOVS RAD TR MODEL FOR EACH TOVS.
!   ZTPP5: TEMPERATURE VERTICALLY INTERPOLATED TO THE TOVS LEVELS.
!   ZQPP5: HUMIDITY PARAMETER VERT. POSTPROCESSED TO THE TOVS LEVELS.
!   ZO3PP5: OZON PARAMETER VERT. POSTPROCESSED TO THE TOVS LEVELS.
!   ZTPP, ZQPP AND ZO3PP: PERTURBATION ARRAYS
!   ZTCCPP5: TCC  POST-PROCESSED
!   ZT2M5 AND ZQ2M5: 2M TEMPERATURE AND RH.
!   ZT2M AND ZQ2M: PERTURBATION ARRAYS
      REAL, DIMENSION(NMXLEN,NMXNVO) ::
     &      ZPRES
     &     ,ZTPP5,ZQPP5,ZO3PP5,ZTCCPP5
     &     ,ZTPP ,ZQPP ,ZO3PP ,ZTCCPP
      REAL, DIMENSION(NMXLEN) ::
     &      ZT2M5,ZQ2M5
     &     ,ZT2M ,ZQ2M

!   ZRADM : MODEL RADIANCES FOR EACH CHANNEL AND EACH TOVS OBS POINT.
      REAL ZRADM (NMXLEN,NMXTCH)

!   IPOSR : POSITION IN CMA OF EACH RADIANCE DATUM
      INTEGER IPOSR(NMXLEN,NMXTCH),IPOSCC(NMXLEN,NMXNVO)
      REAL ZSTDEV(NMXTCHU)
      INTEGER ISIMTY(NMXLEN)
      REAL, DIMENSION(NMXTCHU) ::
     &      ZDEP,ZOM1DEP,ZOM1DEPQC,ZAQC,ZLQC,ZQCW

      INTEGER, INTENT(IN) :: KSET
      INTEGER ILGSET,IABNOB1,ICURPO1,ICMOCH,IAREA1,ISOBT1,ISAT,ICDTYPE
     &       ,IABNOB,ICURPO,INRCH
     &       ,IPOSM,IOBS,INLAMTOP,IAREA,ISOBT,IUSERAD,ISRCHEQ,IX
     &       ,IUSECC,IADDR,ISOBTL(0:4)
     &       ,IPO,ICOUNT,IRCH
      INTEGER JCH,JLEV,JOBS,J
      REAL ZBID,ZDTDFI,ZPSINFL,ZDP5,ZA5,ZA,ZDP,ZZ
     &    ,ZAQCC,ZDEPC,ZLQCC,ZSTDEVC
      LOGICAL LLITERQC,LLVARQCR,LLRMDI,LLVCORR,LLTOVS,LLRAD1C
     &       ,LLFAIL

! Add pointers to accomodate transition between multiple satellite series, 
! id's and subtypes to ISAT.

      INTEGER :: IDESCRIPTOR(3),ISERIES,ISATID,ISUBTYPE,ICOEF

      REAL ZREARTH,ZDTR,ZRTD,ZSATALT,ZRATOE
      DATA ZREARTH/6371.03/ ! radius of earth
      DATA ZDTR/0.0175/,ZRTD/57.2958/ !degres to radians conversion
C     DATA ZSATALT/870.00/ !nominal satellite altitude
      DATA ZSATALT/825.00/ !nominal satellite altitude N15

#include "fcobs.h"
!*

!     ------------------------------------------------------------------

!*       1. PREPARATION OF THE LOGISTIC PARAMETERS
!           --------------------------------------

!           1.1   ILGSET = ACTUAL NUMBER IN SET

      ILGSET = MLNSET(KSET)

!           1.2   SATELLITE NUMBER, AREA, SUB-TYPE

      IABNOB1= MABNOB(1,KSET)
      ICURPO1= MOBPNT(IABNOB1)
      ICMOCH = INTREA(ROBSAR(ICURPO1+NCMOCH))
      IAREA1 = IBITS(ICMOCH, NARETBP, NARETOC)
      ISOBT1 = 1
      ISAT   = IAREA1
      ICDTYPE = MOD(MTYPOB(KSET)/100,1000)
      LLRAD1C = ICDTYPE.EQ.NGTHRB
      LLTOVS  = ICDTYPE.EQ.NGTHR1 .OR. ICDTYPE.EQ.NGTHR2

!           1.2.1 GET ACTUAL SERIES NUMBER

      IDESCRIPTOR(1) = MID_LIST(ISAT,1)
      IDESCRIPTOR(2) = MID_LIST(ISAT,2)
      IDESCRIPTOR(3) = MID_LIST(ISAT,3)
      ICOEF          = MID_LIST(ISAT,4)
      ISERIES  = IDESCRIPTOR(1)
      ISATID   = IDESCRIPTOR(2)
      ISUBTYPE = IDESCRIPTOR(3)

!*          1.3.2 VARQC ON?

      LLITERQC=NITER4D.GE.NITERQC .AND. NITERQC.LE.NITER
     &         .AND. .NOT.LOBSREF .AND. LVARQCG
      LLVARQCR = LVARQC(NVAR(13),NSATEM) .AND. LLITERQC

!           1.4   LAT, LONG, TIME and VIEW ANGLE

      LLFAIL=.FALSE.
      DO J = 1,ILGSET
        IABNOB = MABNOB(J,KSET)
        ICURPO = MOBPNT(IABNOB)
        ZLASAT(J) = ROBSAR(ICURPO+NCMLAT)
        ZLOSAT(J) = ROBSAR(ICURPO+NCMLON)

!*      Get view angle for Meteosat and Goes
        SELECT CASE(ISERIES)
        CASE(1)

          IF(ISUBTYPE == 3) THEN !generic level-1c radiance data

            IFOVOB(J) = INTREA(ROBSAR(ICURPO+NCMFHL+NCMFOVA))
            ISSIOB(J) = INTREA(ROBSAR(ICURPO+NCMFHL+NCMSSIA))
            ZANG2(J) =  ROBSAR(ICURPO+NCMFHL+NCMSAZA) !with new data

            ZRATOE=(ZSATALT+ZREARTH)/ZREARTH
            IF(ISSIOB(J).EQ.0) THEN  ! hirs
              ZANG1(J) = -49.50 + (IFOVOB(J)-1)*1.800
              ZANG2(J) = ABS(ASIN( SIN(ZANG1(J)*ZDTR)*ZRATOE)*ZRTD)
            ELSEIF(ISSIOB(J).EQ.1) THEN  !msu
              ZANG1(J) = -47.37 + (IFOVOB(J)-1)*9.474
              ZANG2(J) = ABS(ASIN( SIN(ZANG1(J)*ZDTR)*ZRATOE)*ZRTD)
            ELSEIF(ISSIOB(J).EQ.3) THEN  !amsu-a
              ZANG1(J) = -48.333333 + (IFOVOB(J)-1)*3.333333
C             ZANG2(J) = ABS(ASIN( SIN(ZANG1(J)*ZDTR)*ZRATOE)*ZRTD)
            ELSEIF(ISSIOB(J).EQ.4) THEN  !amsu-b
              ZANG1(J) = -48.95 + (IFOVOB(J)-1)*1.100
C             ZANG2(J) = ABS(ASIN( SIN(ZANG1(J)*ZDTR)*ZRATOE)*ZRTD)
            ELSE
              LLFAIL=.TRUE.
            ENDIF

          ELSE
            ZANG1(J)= 0.0
            ZANG2(J)= 0.0
          ENDIF

          CASE(3)
            ZANG2(J) = ROBSAR(ICURPO+NCMFHL+NCMSLC)/100.0
          CASE(4)
            ZANG2(J) = ROBSAR(ICURPO+NCMFHL+NCMSLC)/100.0
          CASE DEFAULT
            ZANG2(J) = 0.0
        END SELECT
        
        ITIMOB(J) = INTREA(ROBSAR(ICURPO+NCMETM))
        IF(ROBSAR(ICURPO+NCMALT).EQ.RMDI) THEN
          ZORSAT(J) = RMDI
        ELSEIF(ROBSAR(ICURPO+NCMALT).GT. 10000. .OR.
     &         ROBSAR(ICURPO+NCMALT).LT.-10000.) THEN
          ZORSAT(J) = RMDI
        ELSE
          ZORSAT(J) = ROBSAR(ICURPO+NCMALT) * RG
        ENDIF
      ENDDO
      IF(LLFAIL) CALL ABOR1
     &    ('TOVCLRTL: UNRECOGNIZED SATELLITE SENSOR INDICATOR')

!*          1.5   NUMBER OF TOVS CHANNELS AND CHANNEL NUMBERS

      INRCH  = MNRCH(ISOBT1,IAREA1)
      DO JCH=1,INRCH
        ICH(JCH) = MCHNUM(JCH,ISOBT1,IAREA1)
      ENDDO

!     ------------------------------------------------------------------

!*       2. INTERPOLATE(OR POSTPROCESS OR EXTRACT) THE MODEL VARIABLES
!*          TO THE PRESSURE LEVELS OF THE RADIATIVE TRANSFER CODE.
!           ----------------------------------------------------------

!*          2.1   GET SOME MODEL SURFACE FIELDS

      DO J = 1,ILGSET
        IABNOB  = MABNOB(J,KSET)
        ICURPO  = MOBPNT(IABNOB)
        IPO = ICURPO+NCMFHL
        ZLS5(J) = ECLSMA(IABNOB)
        ZLS(J)  = 0.
        ZAL5(J) = ECALBE(IABNOB)
        ZAL(J)  = 0.
        IPOSM   = MAPOMM(IABNOB)
        IF(LTOVSCV.AND.LLRAD1C) THEN
          ZTS5(J) = TOVSCVX5(IPOSM,1)
          ZTS(J)  = TOVSCVX(IPOSM,1)
          ROBSAR(IPO+NCM1BCP14A)=TOVSCVX(IPOSM,1)
     &                          +TOVSCVX5(IPOSM,1)
        ELSE
          ZTS5(J) = GSSTS5(IPOSM)
          ZTS(J)  = GSSTS (IPOSM)
        ENDIF
        ZWS5(J) = GSSWS5(IPOSM)
        ZWS(J)  = GSSWS (IPOSM)
        ZSN5(J) = GSSSN5(IPOSM)
        ZSN(J)  = GSSSN (IPOSM)
        ZOROG(J)= 0.
      ENDDO

!*          2.2   INTERPOLATION PREPARATION 

      CALL PREINT(NMXLEN,KSET,
     &            ZOROG5,
     &            ZPRESH5,ZPRESF5,ZGEOPH5,ZGEOPF5,
     &            ZPXP5,ZPXPD5,ZPXZ5,ZPXZD5,ZCP5,ZRF5,ZKAP5,
     &            ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,
     &            ZTSTAR5,ZT05,
     &            ZDELP5,ZRDELP5,ZLNPR5,ZALPH5,ZRTGR5,
     &            ZRPRE5,ZRPP5)
      CALL PREINTTL (NMXLEN,KSET,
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

!*          2.3   CLOUD COVER AND LIQUID WATER CONTENT

      CALL PREINTC  (NMXLEN,KSET,ZCLWF5,ZCIWF5,ZCCF5)
      CALL PREINTCTL(NMXLEN,KSET,ZCLWF ,ZCIWF ,ZCCF )

!           2.4   COPE WITH Q NEGATIVE

      CALL QNEGLIMTL(ZQF(1,1),ZQF5(1,1)
     &              ,1,NMXLEN,1,NFLEVG,1,ILGSET,1,NFLEVG)
      CALL QNEGLIM(ZQF5(1,1),1,NMXLEN,1,NFLEVG,1,ILGSET,1,NFLEVG)

!*          2.6   PREPARE THE ARRAY CONTAINING THE PRESSURE LEVELS TO
!*                INTERPOLATE TO. STRAIGHT COPY OF VALUES SET UP IN
!*                RADPRE.
!*                REMEMBER WHICH LEVELS ARE ABOVE MODEL TOP

      IF(NLSAT.GT.NMXNVO) THEN
        WRITE(NULERR,*) ' NLSAT: ',NLSAT,' NMXNVO: ',NMXNVO
        CALL ABOR1('TOVCLRTL: INCORRECT DIMENSION, NLSAT>NMXNVO')
      ENDIF
      IOBS=1
      INLAMTOP=0
      DO JLEV = 1,NLSAT
        IF(RADPRE(JLEV).LT.ZPRESF5(IOBS,1)) INLAMTOP=JLEV
        ZPRES(:,JLEV) = RADPRE(JLEV)
      ENDDO

!*          2.7   PERFORM THE INTERPOLATION OF TEMPERATURE FROM THE
!*                NFLEVG MODEL LEVELS TO THE NLSAT SATELLITE LEVELS.
!*                'TV1' means T, Q and O3.

      ICOUNTX(:)=NLSAT
      CALL PPOBSA(NMXLEN,'TV1',KSET,ICOUNTX,ZPRES,
     &            ZOROG5,
     &            ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,
     &            ZBID,ZBID,ZTF5,ZQF5,ZO3F5,
     &            ZTSTAR5,ZT05,ZLNPR5,ZALPH5,
     &            ZBID,ZBID,ZTPP5,ZBID,ZBID,ZQPP5,ZBID,ZO3PP5,ZBID)
      CALL PPOBSATL(NMXLEN,'TV1',KSET,ICOUNTX,ZPRES,
     &            ZOROG5,
     &            ZPRESH,ZPRESF,ZPXP,ZPXPD,
     &            ZBID,ZBID,ZTF,ZQF,ZO3F,
     &            ZTSTAR,ZT0,ZLNPR,ZALPH,
     &            ZBID,ZBID,ZTPP,ZBID,ZBID,ZQPP,ZBID,ZO3PP,ZBID,
     &            ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,
     &            ZBID,ZBID,ZTF5,ZQF5,ZO3F5,
     &            ZTSTAR5,ZT05,ZLNPR5,ZALPH5)

      IF(.NOT.LGSMO3) THEN
        DO JLEV = 1,NLSAT
          DO JOBS = 1,ILGSET
            ZO3PP5(JOBS,JLEV)=O3CLRT(JLEV)
            ZO3PP (JOBS,JLEV)=0.
          ENDDO
        ENDDO
      ENDIF

!*          2.10  PERFORM THE POST-PROCESSING OF 2M TEMPERATURE AND HUMIDITY.
!                 WHILE WAITING FOR A MORE POWERFUL PHYSICS:
!                 A)  T2M IS TAKEN EQUAL TO T(NFLEVG): LOWEST MODEL LEVEL,
!                 B) HU2M IS TAKEN EQUAL TO HU(NLSAT): LOWEST TOVS LEVEL.

      DO JOBS = 1,ILGSET
        ZT2M5(JOBS) = ZTF5(JOBS,NFLEVG)
        ZT2M (JOBS) = ZTF (JOBS,NFLEVG)
        ZQ2M5(JOBS) = ZQPP5(JOBS,NLSAT)
        ZQ2M (JOBS) = ZQPP (JOBS,NLSAT)
      ENDDO

!*          2.10b FIND OUT PRESSURE AT THE 'STATION HEIGHT' OF EACH
!                 TOVS LOCATION. THE POST PROCESSING ROUTINE FOR MEAN
!                 SEA LEVEL PRESSURE IS USED. FIRST ADJUST T2M AND TS
!                 TO NEW HEIGHT (-6.5 K/KM).

      ZDTDFI=RDTDZ1/RG
      DO JOBS = 1,ILGSET
        IF(ZORSAT(JOBS).EQ.RMDI) THEN
          ZORDIF(JOBS) = 0.
        ELSE
          ZORDIF(JOBS) = ZOROG5(JOBS)-ZORSAT(JOBS)
        ENDIF
      ENDDO
      CALL PPPMER(NMXLEN,1,ILGSET,ZPRESH5(1,NFLEVG)
     &           ,ZORDIF,ZTSTAR5,ZT05,ZPS5)
      CALL PPPMERTL (NMXLEN,1,ILGSET,ZPRESH (1,NFLEVG)
     &              ,ZORDIF,ZTSTAR ,ZT0 ,ZPS ,
     &              ZPRESH5(1,NFLEVG),ZTSTAR5,ZT05)

!*          2.11  IF ANY OF THE 40 LEVELS ARE WITHIN 20 MBAR OF THE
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
        DO JOBS = 1,ILGSET
          ZDP5=ZPS5(JOBS)-ZPRES(JOBS,JLEV)
          ZDP =ZPS (JOBS)
          IF(ABS(ZDP5).LT.ZPSINFL) THEN
            ZA5=0.5*(1.+SIN(RPI/ZPSINFL*(ZDP5-ZPSINFL*0.5)))
            ZA =0.5*COS(RPI/ZPSINFL*(ZDP5-ZPSINFL*0.5))
     &         *(RPI/ZPSINFL)*ZDP
            IF(ZA5.LE.0.0001) ZA=0.
            ZA5=MAX(ZA5,0.0001)
            ZTPP (JOBS,JLEV)=ZA5*ZTPP (JOBS,JLEV)+ZA*ZTPP5(JOBS,JLEV)
     &                      +(1.-ZA5)*ZT2M(JOBS)-ZA*ZT2M5(JOBS)
            ZTPP5(JOBS,JLEV)=ZA5*ZTPP5(JOBS,JLEV)
     &                       +(1.-ZA5)*ZT2M5(JOBS)
            ZQPP (JOBS,JLEV)=ZA5*ZQPP (JOBS,JLEV)+ZA*ZQPP5(JOBS,JLEV)
     &                       +(1.-ZA5)*ZQ2M (JOBS) - ZA*ZQ2M5(JOBS) 
            ZQPP5(JOBS,JLEV)=ZA5*ZQPP5(JOBS,JLEV)
     &                       +(1.-ZA5)*ZQ2M5(JOBS)
          ENDIF
        ENDDO
      ENDDO

!*          2.12  SEARCH CMA FOR RADIANCES AND TCC

      ICOUNTR(:)=0
      ICOUNTTC(:)=0
!     1=hirs, 2=msu, 3=amsu-a/b,  For the Jo-table only.
      ISOBTL(0:4)=(/1,2,1,3,3/)
      OBS_LOOP1: DO JOBS = 1,ILGSET
        IABNOB = MABNOB(JOBS,KSET)
        ICURPO = MOBPNT(IABNOB)
        ICMOCH = INTREA(ROBSAR(ICURPO+NCMOCH))
        IAREA  = IBITS(ICMOCH, NARETBP, NARETOC)

C       ISOBT for level-1c depends on sensor type
        IF(LLRAD1C) THEN
          ISOBT=ISOBTL(ISSIOB(JOBS))
        ELSE
          ISOBT=IBITS(ICMOCH, NRETTBP, NRETTOC)
        ENDIF

!*          2.12.1  Extract radiances from CMA
!*                  ZRCH is radiance channel number
        IUSERAD= NINT(PFJO(2,NSATEM,ISOBT,NVAR(13),IAREA))
        IF(IUSERAD.NE.-1) THEN
          CALL EXTPRES(NMXLEN,NMXTCH,JOBS,KSET,NVNUMB(50),ICOUNTR
     &                ,IPOSR,ZRCH)
        ENDIF

C       Modify level-1c MSU channel indices based on sensor type
        IF(LLRAD1C) THEN
          DO J=1,ICOUNTR(JOBS)
            IF(ISSIOB(JOBS).EQ.1) ZRCH(JOBS,J)=ZRCH(JOBS,J)+20. !msu
            IF(ISSIOB(JOBS).EQ.3) ZRCH(JOBS,J)=ZRCH(JOBS,J)+27. !amsua
            IF(ISSIOB(JOBS).EQ.4) ZRCH(JOBS,J)=ZRCH(JOBS,J)+42. !amsub
          ENDDO
        ENDIF

!*          2.12.2  Cross check against ICH-list of wanted radiances

        DO J=1,ICOUNTR(JOBS)
          IX=ISRCHEQ(INRCH,ICH,1,NINT(ZRCH(JOBS,J)))
          IF(IX.GT.INRCH) THEN
            WRITE(NULERR,*) ' CHANS: ',J,INRCH,(ICH(JCH),JCH=1,INRCH)
     &                     ,' TARGET: ',NINT(ZRCH(JOBS,J))
     &                     ,ROBSAR(ICURPO+NCMLAT)*RDEGREES
     &                     ,ROBSAR(ICURPO+NCMLON)*RDEGREES
            CALL ABOR1
     &         ('ERROR TOVCLRTL: UNEXPECTED RAD CHAN NUMBER IN CCMA')
          ENDIF
        ENDDO

!*          2.12.3  Extract total cloud from CMA
!*                  ZPPC is obs pressure

        IUSECC = NINT(PFJO(2,NSATEM,ISOBT,NVAR(17),IAREA))
        IF(IUSECC.NE.-1) THEN
          CALL EXTPRES(NMXLEN,NMXNVO,JOBS,KSET,NVNUMB(52),ICOUNTTC
     &                ,IPOSCC,ZPPC)
        ENDIF

      ENDDO OBS_LOOP1

!*          2.13  POST-PROCESSING OF TOTAL CLOUD COVER

      CALL PPOBSAA(NMXLEN,'TCC',KSET,ICOUNTTC,ZPPC,
     &             ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZCLWF5,ZCIWF5,ZCCF5,
     &             ZBID,ZBID,ZBID,ZTCCPP5)
      CALL PPOBSAATL(NMXLEN,'TCC',KSET,ICOUNTTC,ZPPC,
     &             ZPRESH,ZPRESF,ZPXP,ZPXPD,ZCLWF,ZCIWF,ZCCF,
     &             ZBID,ZBID,ZBID,ZTCCPP,
     &             ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZCLWF5,ZCIWF5,ZCCF5)

!*
! -----------------------------------------------------------------

!*       3. CALL OF RADTRTL WHICH IS THE INTERFACE ROUTINE TO THE
!*          RADIATIVE TRANSFER MODEL COMPUTING THE RADIANCES ZRADM
!           ------------------------------------------------------

!           3.1   EXTRACT 1D-VAR TS AND STRATOSPHERIC TEMPERATURE
!                 FROM OPTIONAL PART OF CMA HEADER

      

      IF(LLRAD1C) THEN
         
          ZEM5(1:ILGSET,:)=1.
          LLRMDI=.FALSE.
          DO JOBS = 1,ILGSET
            IABNOB = MABNOB(JOBS,KSET)
            ICURPO = MOBPNT(IABNOB)
            IPO = ICURPO+NCMFHL
            DO JLEV = 1,INLAMTOP
              ZTPP5(JOBS,JLEV)=273.0                  !dummy strat
              ZTPP (JOBS,JLEV)=0.
            ENDDO
            DO J=1,ICOUNTR(JOBS)
              ZEM5(JOBS,J)=ROBSAR(IPOSR(JOBS,J)+NCMPER) !use NCMPER slot
              LLRMDI=LLRMDI .OR. ZEM5(JOBS,J).EQ.RMDI
            ENDDO
            ZOZON5(JOBS)= 347.0
            ZCLDP5(JOBS)= 500.0
            ZCLDA5(JOBS)= 0.0
          ENDDO
          IF(LLRMDI) CALL ABOR1('TOVCLRTL: LEVEL-1C INFO MISSING')

      ELSEIF(LLTOVS) THEN

          ZEM5(1:ILGSET,:)=1.
          LLRMDI=.FALSE.
          DO JOBS = 1,ILGSET
            IABNOB = MABNOB(JOBS,KSET)
            ICURPO = MOBPNT(IABNOB)
            IPO = ICURPO+NCMFHL
            DO JLEV = 1,INLAMTOP
              ZTPP5(JOBS,JLEV)=
     &         ROBSAR(IPO+NCM11DL+(JLEV-1)*NO1DVVA+NCM1DVT2-1)
              LLRMDI=LLRMDI .OR. ZTPP5(JOBS,JLEV).EQ.RMDI
              ZTPP (JOBS,JLEV)=0.
            ENDDO
            ZTS5(JOBS)  = ROBSAR(IPO+NCM11DS+NCM1DAST-1)
            ZTS(JOBS)   = 0.
            DO J = 1 , ICOUNTR(JOBS)
              IRCH=NINT(ZRCH(JOBS,J))
              IF(ANY(IRCH.EQ.(/21,22,23,24/))) THEN
                ZEM5(JOBS,J)  = ROBSAR(IPO+NCM11DS+NCM1DAME-1)
                LLRMDI=LLRMDI .OR. ZEM5(JOBS,J).EQ.RMDI
              ENDIF
            ENDDO
            ZOZON5(JOBS)= ROBSAR(IPO+NCM11DS+NCM1DATO-1)
            ZCLDP5(JOBS)= ROBSAR(IPO+NCM11DS+NCM1DACP-1)
            ZCLDA5(JOBS)= ROBSAR(IPO+NCM11DS+NCM1DACA-1)
            LLRMDI=LLRMDI              .OR. ZTS5(JOBS)  .EQ.RMDI
     &       .OR. ZOZON5(JOBS).EQ.RMDI
     &       .OR. ZCLDP5(JOBS).EQ.RMDI .OR. ZCLDA5(JOBS).EQ.RMDI
          ENDDO
          IF(LLRMDI) CALL ABOR1('TOVCLRTL: 1D-VAR INFO MISSING')

      ENDIF


      ZEM(1:ILGSET,:) = 0.
      ZCLDP(1:ILGSET) = 0.
      ZCLDA(1:ILGSET) = 0.
      ZOZON(1:ILGSET) = 0.

      CALL RADTRTL(
     &           ZLASAT,ZLOSAT,ZANG2,ITIMOB,
     &           ICOEF,ICOUNTR,ZRCH,
     &           NMXLEN,ILGSET,
     &           ZTPP ,ZQPP ,ZO3PP ,ZPS, ZTS ,ZOROG ,ZLS,
     &           ZAL,ZSN,ZWS,ZT2M ,ZQ2M ,
     &           ZEM,ZOZON,ZCLDP,ZCLDA,     
     &           ZTPP5,ZQPP5,ZO3PP5,ZPS5,ZTS5,ZOROG5,ZLS5,
     &           ZAL5,ZSN5,ZWS5,ZT2M5,ZQ2M5,
     &           ZEM5,ZOZON5,ZCLDP5,ZCLDA5,     
     &           ZRADM)
!*
! -----------------------------------------------------------------

!*       4. COMPUTATION OF THE COST FUNCTION IN RADIANCE SPACE.
!           ---------------------------------------------------
      ISIMTY(:)=0

!*          4.1  COMPUTATION OF THE NORMALISED (BIAS CORRECTED)
!*               DEPARTURES FOR CLEAR RADIANCES:
!*               (Robs - Rbias - Rmodel)/Sigmao -----> ARRAY ZDEP.
!*               COMPUTE JO

      OBS_LOOP2: DO JOBS = 1,ILGSET
        IABNOB = MABNOB(JOBS,KSET)
        ICURPO = MOBPNT(IABNOB)
        ICMOCH = INTREA(ROBSAR(ICURPO+NCMOCH))
        IAREA  = IBITS(ICMOCH, NARETBP, NARETOC)

C       ISOBT for level-1c depends on sensor type
        IF(LLRAD1C) THEN
          ISOBT=ISOBTL(ISSIOB(JOBS))
        ELSE
          ISOBT=IBITS(ICMOCH, NRETTBP, NRETTOC)
        ENDIF

!*             4.1.3  Calculate departures
!*                    ZOM1DEP=ZDEP, i.e. no inter-channel correlation

        IUSERAD= NINT(PFJO(2,NSATEM,ISOBT,NVAR(13),IAREA))
        ICOUNT=0
        CALL DEPART(NMXLEN,NMXTCH,NMXTCHU,
     &              IUSERAD,JOBS,KSET,ICOUNT,ICOUNTR,IPOSR,
     &              NVAR(13),ZDEP,ZSTDEV,ZAQC,ZLQC,ZRCH,ZRCH,
     &              ZRADM,ZRADM,ZPRESH5,ISIMTY)

!*             4.1.4  COST-FUNCTION COMPUTATION AND VARQC

        IF(ICOUNT.NE.0) THEN
          ZOM1DEP(1:ICOUNT)=ZDEP(1:ICOUNT)
          LLVCORR=.FALSE.
          IADDR=1
          CALL JOCOST(0,NSATEM,IABNOB,
     &                ZDEP(IADDR),ZOM1DEP(IADDR),ICOUNTR(JOBS),
     &                ZAQC(IADDR),ZLQC(IADDR),LLVARQCR,
     &                PFJO(1,NSATEM,ISOBT,NVAR(13),IAREA),
     &                PFJO(2,NSATEM,ISOBT,NVAR(13),IAREA),
     &                ZQCW(IADDR),ZOM1DEPQC(IADDR),LLVCORR,ZZ,1)
          CALL SETQCCMA(NMXLEN,NMXTCH,NMXTCHU,LLVARQCR
     &                 ,JOBS,ICURPO,ICOUNTR,IPOSR
     &                 ,ZOM1DEPQC(IADDR),ZQCW(IADDR))
          IF(LLVARQCR) THEN
            CALL PRTQC(NMXLEN,NMXTCH,NMXTCHU
     &                ,JOBS,ICURPO,ICOUNTR,'RAD'
     &                ,ZDEP(IADDR),ZOM1DEP(IADDR),ZOM1DEPQC(IADDR)
     &                ,ZSTDEV(IADDR),ZRCH,ZQCW(IADDR))
          ENDIF
        ENDIF

!*             4.1.5  CALCULATE TOTAL CLOUD DEPARURES

        IF(ICOUNTTC(JOBS).EQ.1) THEN
          ICOUNT=0
          IUSECC = NINT(PFJO(2,NSATEM,ISOBT,NVAR(17),IAREA))
          CALL DEPART(NMXLEN,NMXNVO,1,
     &                IUSECC,JOBS,KSET,ICOUNT,ICOUNTTC,IPOSCC,
     &                NVAR(17),ZDEPC,ZSTDEVC,ZAQCC,ZLQCC,ZPPC,ZPPC,
     &                ZTCCPP5,ZTCCPP5,ZPRESH5,ISIMTY)
        ELSEIF(ICOUNTTC(JOBS).NE.0) THEN
          CALL ABOR1('ERROR TOVCLRTL: MORE THAN ONE TCC NOT ALLOWED')
        ENDIF

      ENDDO OBS_LOOP2

!     ------------------------------------------------------------------

!*       5. TOVS DATA MAY CONTAIN THICKNESS AND PWC DATA, TOO.

      CALL SATEMTL(KSET,PFJO)

!     ------------------------------------------------------------------

!*       9.  RETURN

      RETURN
      END SUBROUTINE TOVCLRTL
