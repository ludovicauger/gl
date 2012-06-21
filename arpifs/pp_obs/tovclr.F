      SUBROUTINE TOVCLR(KSET,PFJO)

!**** *TOVCLR* - OBS OPERATOR ROUTINE FOR TOVS CLEAR RADIANCES

!     PURPOSE.
!     -------
!     COMPUTE THE RADIANCES FROM THE MODEL VARIABLES, THEN
!     THE COST FUNCTION IN THE RADIANCE SPACE, AND EVENTUALLY
!     (FINALEMENT) THE GRAD OF THE COST FUNCTION WITH RESPECT
!     TO MODEL VARIABLES AT OBS POINTS.

!**   INTERFACE.
!**   ---------
!**   *CALL* * TOVCLR(KSET,PFJO)*  (FROM TASKOB)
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
!    ( ) RADTR: INTERFACE ROUTINE TO THE TOVS RADIANCE COMPUTATION
!    ( ) DEPART: Calculate obs minus model departure
!    ( ) SETQCCMA: Write to CMA QC and O-1 info
!    ( ) PRTQC: Print VarQC Info
!    ( ) ADVAR: INTERFACE TO TOVS 1DVAR
!    ( ) ADVFL: GET AND PUT ADVAR INFO FROM/TO ROBSAR
!    ( ) DVSSMI: INTERFACE TO SSM/I 1DVAR
!    ( ) DVSFL: GET AND PUT DVSSMI INFO FROM/TO ROBSAR

!     AUTHOR: JEAN PAILLEUX
!     DATE  : 90-11-30

!     MODIFICATIONS
!     -------------
!     EA910701 - Reduce Ps, Ts and T2m to TOVS height
!     EA920302 - Speed up the 'departure loop'
!     EA920304 - Add lowest level u & v for TOVS
!     EA920818 - New version of RT-code
!     EA930224 - GPPREF/H
!     EA930921 - Bug in Jo-comp. when inter-chan corr present.
!     JNT940511 - check on negative humidity only if not LNEGHYP.
!     EA940615 - Inflate TOVS obs error by 50%
!      JEAN PAILLEUX: ALL THE TIME UNTIL AUTUMN 1991
!     Mike Fisher   04/04/95 ECMWF - move adjoint to a separate routine
!     H. Jarvinen 95/09/15 - New CMA- file format
!     H. Jarvinen 95/09/15 - Interface to ADVAR in the screening run
!     Mike Fisher 96/03/13 - use QNEGLIM to limit negative humidities
!     L. Isaksen  96/02/20 - NFLEV --> NFLEVG
!     E.Andersson 96/06/03 - Use DEPART and SETQCCMA subroutines
!     E.Andersson 96/06/26 - VarQC for TOVS
!     E.Andersson 96/10/15 - Manage TOVS usage through black list
!     E.Andersson 97/01/13 - Prepare for RTOVS
!     H. Jarvinen 96/07/15 - Accommodate SSM/I data
!     R. Saunders 97/08/11 - Make Surface emissivity, cloud and ozone 
!                            variables in control vector
!     E.Andersson 97/08/05 - Use PREINT and PPOBSA
!     E.Andersson 97/11/17 - GOM-variables more flexible. Add O3.
!     Rose Munro  97/11/26 - Modify to accomodate multiple satellite 
!                            series, id's and subtypes in a general way
!     E. Gerard   98/08/11 - Call to DVSSMI vectorized
!                            Use of more than one DMSP satellite in DVSSMI 
!     E.Andersson 98/08/03 - TOVS control variable
!     R. Saunders 98/08/15 - Modified for RTTOV5 interface
!     H. Jarvinen 98/09/30 - Allow running the last trajectory with ECMA
!     A. McNally  98/11/11 - TOVS level-1c radiances

!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,NPPM     ,LGPL     ,LGPA
      USE YOMDIMO  , ONLY : NMXSOBT  ,NMXAREA  ,NMXLEN   ,NLSAT    ,
     &            NMXTCH   ,NMXTCHU
      USE YOMCMA   , ONLY : NMXNVO   ,NMXVAR   ,NMXOTP   ,NO1DVVA  ,
     &            NRESUPD
      USE YOMCST   , ONLY : RPI      ,RG
      USE YOMSTA   , ONLY : RDTDZ1   ,STPRE
      USE YOMLUN   , ONLY : NULOUT   ,NULERR
      USE YOMCT0   , ONLY : LOBSREF  ,LSCREEN  ,LOBSC1
      USE YOMCOSJO , ONLY : NVAR     ,NITERQC  ,LVARQCG  ,LVARQC
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT   ,MAPOMM
      USE YOMCOCTP , ONLY : NSATEM   ,NSSMI    ,NGTHRB   ,NGTHR1   ,
     &            NGTHR2
      USE YOMCMHDR , ONLY : NCMFHL   ,NCMRLN   ,NCMOCH   ,NCMDAT   ,
     &            NCMETM   ,NCMLAT   ,NCMLON   ,NCMALT   ,NRETTBP  ,
     &            NRETTOC  ,NARETBP  ,NARETOC  ,NCM11DS  ,NCM1DAST ,
     &            NCM1DAME ,NCM1DATO ,NCM1DACP ,NCM1DACA ,NCM11DL  ,
     &            NCM1DVT2 ,NCMFHL   ,NCMSLC   ,
     &            NCMFOVA  ,NCMSSIA  ,NCMSAZA  ,
     &            NCM1BCP1A,NCM1BCP2A,NCM1BCP3A,NCM1BCP4A,NCM1BCP5A,
     &            NCM1BCP6A,NCM1BCP7A,NCM1BCP8A,NCM1BCP9A,NCM1BCP10A,
     &            NCM1BCP11A,NCM1BCP12A,NCM1BCP13A,NCM1BCP14A,
     &            NCM1DVT2 ,NCMSLC
      USE YOMCMBDY , ONLY : NCMPER
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMCTOBS , ONLY : ECALBE   ,ECLSMA
      USE YOMMVO   , ONLY : GSSTS    ,GSSWS    ,GSSSN    ,LGSMO3
      USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,MABNOB
      USE YOMTVRAD , ONLY : RADPRE   ,MNRCH    ,MCHNUM   ,O3CLRT   ,
     &            MID_LIST ,TOVSCVX  ,
     &            TVTSBGE_LAND,TVTSBGE_SEA,TVTSBGE_ICE
      USE YOMVAR   , ONLY : NITER    ,NITER4D  ,NUPTRA   ,LTOVSCV
      USE YOMANCS  , ONLY : NMDI     ,RMDI     ,RDEGREES
      USE YOMCT0B  , ONLY : LECMWF
      USE YOEVDF   , ONLY : RTFREEZ

      IMPLICIT NONE

      REAL PFJO(2,NMXOTP,NMXSOBT,NMXVAR,NMXAREA)

!   LOCAL ARRAYS FOR LATITUDE,LONGITUDE,DATE,TIME,SATID,CHANNEL NUMBERS.
      REAL, DIMENSION(NMXLEN) ::
     &      ZLASAT,ZLOSAT,ZANG1,ZANG2,ZORSAT,ZORDIF
      INTEGER, DIMENSION(NMXLEN) ::
     &         IDATOB,ITIMOB,ISSIOB,IFOVOB,
     &         ICURPOS
      INTEGER ICH(NMXTCHU)

!   ARRAYS DESCRIBING THE CONSTANT SURFACE FIELDS...
      REAL, DIMENSION(NMXLEN) ::
     &      ZOROG5,ZLS5,ZAL5

!   ARRAYS DESCRIBING THE PHYSICAL SURFACE FIELDS
      REAL, DIMENSION(NMXLEN) ::
     &      ZSN5,ZWS5,ZTS5,ZOZON5,ZCLDP5,ZCLDA5
     &     ,ZTSTAR5,ZT05,ZPS5

!   ZUF5   :   MODEL U-COMPONENT
!   ZVF5   :   MODEL V-COMPONENT
!   ZTF5   :   MODEL TEMPERATURE
!   ZQF5   :   MODEL SPECIFIC HUMIDITY
!   ZO3F5  :   MODEL OZON
!   ZCLWF5 :   MODEL CLW
!   ZCIWF5 :   MODEL CIW
!   ZCCF5  :   MODEL CC

      REAL, DIMENSION(NMXLEN,0:NFLEVG) ::
     &      ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,ZCLWF5,ZCIWF5,ZCCF5
      REAL, DIMENSION(NMXLEN,NFLEVG) ::
     &      ZRF5,ZCP5,ZKAP5

!   Z...5  :   VARIABLES FOR TRAJECTORIES
!   ZPRESH5:   HALF LEVEL PRESSURE VALUES AT OBS POINTS OF SET KSET
!   ZPRESF5:   FULL ...............................................
!   ZGEOPH5:   HALF LEVEL GEOPOTENTIAL VALUES AT OBS POINTS OF SET KSET
!   ZGEOPF5:   FULL ...............................................
!   ZPXP5  :   INTERMEDIATE VARIABLES (SEE PPINIT)
!   ZPXPD5 :   ...................................
      REAL, DIMENSION(NMXLEN,0:NFLEVG) ::
     &      ZPRESH5,ZGEOPH5
      REAL, DIMENSION(NMXLEN,NFLEVG) ::
     &      ZPRESF5,ZGEOPF5
      REAL, DIMENSION(NMXLEN,0:NFLEVG,NPPM) ::
     &      ZPXP5,ZPXPD5,ZPXZ5,ZPXZD5
      REAL, DIMENSION(NMXLEN,NFLEVG) ::
     &      ZALPH5,ZLNPR5,ZDELP5,ZRDELP5,ZRTGR5,ZRPRE5,ZRPP5

!   COUNTERS AND "OBSERVED PRESSURES"
      INTEGER, DIMENSION(NMXLEN) ::
     &         ICOUNTTC,ICOUNTR,ICOUNTX
      REAL ZRCH(NMXLEN,NMXTCH)
      REAL ZEM5(NMXLEN,NMXTCH)
      REAL ZPPC(NMXLEN,NMXNVO)

!   ZPRES:  PRESSURE VALUES OF THE TOVS RAD TR MODEL FOR EACH TOVS.
!   ZTPP5:  TEMPERATURE VERTICALLY INTERPOLATED TO THE TOVS LEVELS.
!   ZQPP5:  HUMIDITY PARAMETER VERT. POSTPROCESSED TO THE TOVS LEVELS.
!   ZO3PP5: OZON PARAMETER VERT. POSTPROCESSED TO THE TOVS LEVELS.
!   ZTCCPP5: TCC  POST-PROCESSED
!   ZT2M5 AND ZQ2M5: 2M TEMPERATURE AND Q.
      REAL, DIMENSION(NMXLEN,NMXNVO) ::
     &      ZPRES,ZTPP5,ZQPP5,ZO3PP5,
     &      ZTCCPP5
      REAL, DIMENSION(NMXLEN) ::
     &      ZT2M5,ZQ2M5

!   ZRADM5: MODEL RADIANCES FOR EACH CHANNEL AND EACH TOVS OBS POINT.
      REAL ZRADM5(NMXLEN,NMXTCH)

!   IPOSR : POSITION IN CMA OF EACH RADIANCE DATUM
      INTEGER IPOSR(NMXLEN,NMXTCH),IPOSCC(NMXLEN,NMXNVO)
      REAL ZSTDEV(NMXTCHU)
      INTEGER ISIMTY(NMXLEN)
      REAL, DIMENSION(NMXTCHU) ::
     &      ZDEP,ZOM1DEP,ZOM1DEPQC,ZAQC,ZLQC,ZQCW

!   PARAMETERS/ARRAYS OF THE INTERFACE TO ADVAR:

!     JPMXCH       I    MAX. NUMBER OF CHANNELS IN ATOVS REPORTS
!     JP1DIN       I    LENGTH OF THE INPUT  ARRAY TO ADVAR
!     JP1DOUT      I    LENGTH OF THE OUTPUT ARRAY OF ADVAR

      INTEGER, PARAMETER :: JPMXCH=47
      INTEGER, PARAMETER :: JP1DIN=110
      INTEGER, PARAMETER :: JP1DOUT=450

      INTEGER ICHOUT(JPMXCH),ICH1D(JPMXCH)
      REAL ZIN(JP1DIN)
      REAL ZTIN(NLSAT), ZQIN(NLSAT), ZO3IN(NLSAT)
      REAL ZCLAIN(NLSAT), ZCLQIN(NLSAT)
      REAL ZU10IN, ZV10IN, ZPSIN, ZTSIN
      REAL ZORIN,  ZLSIN,  ZT2IN, ZQ2IN
      REAL ZOUT(JP1DOUT)
      REAL ZOUTM(JPMXCH), ZOUTB(JPMXCH), ZOUTS(JPMXCH)
      REAL ZOUTDZ(15)

!   PARAMETERS/ARRAYS OF THE INTERFACE TO SSMI:

      INTEGER, PARAMETER :: JPBUFLEN=60
      INTEGER, PARAMETER :: JPSSMCH=7
      INTEGER, PARAMETER :: JPL1DOUT=500

      REAL, DIMENSION(NMXLEN,NFLEVG) ::
     &      ZSTIN,ZSQIN,ZSCLQIN
      REAL, DIMENSION(NMXLEN) ::
     &      ZSU10IN,ZSV10IN,ZSPSIN
      INTEGER ISSMCH(NMXLEN,JPSSMCH)
      REAL ZBUFSAT (NMXLEN,JPBUFLEN)
      REAL ZLAT(NMXLEN),ZLON(NMXLEN)
      REAL ZTBBIAS(JPSSMCH),ZTBSD(JPSSMCH)
      REAL ZTBMOD(NMXLEN,JPSSMCH),ZTBMOD0(NMXLEN,JPSSMCH)
      REAL Z1DOUT(NMXLEN,JPL1DOUT)
      REAL PRED(8,1)

      INTEGER, INTENT(IN) :: KSET
      INTEGER ILGSET,IABNOB1,ICURPO1,ICMOCH,IAREA1,ISOBT1,ISAT,ICDTYPE
     &       ,IBUFLEN,ISSMNCH,IL1DOUT,IABNOB,ICURPO,INRCH
     &       ,IPOSM,IOBS,INLAMTOP,IAREA,ISOBT,IUSERAD,IC,ISRCHEQ,IX
     &       ,IUSECC,IREPLN,IMXCH,IS,IFIL,INCH1D,IBOTLV,IDEBUG
     &       ,IMODEDV,IOCHANNEL,IRTLEV,ITOPLV,IPO,ICOUNT
     &       ,IADDR,I,IRCH,ISOBTL(0:4)
      INTEGER JCH,JLEV,JOBS,J
      REAL ZBID,ZDTDFI,ZPSINFL,ZDP5,ZA5,ZZ,ZAQCC,ZDEPC,ZLQCC,ZSTDEVC
     &    ,ZTSER
      LOGICAL LLSSMI,LLTOVS,LLITERQC,LLVARQCR,LL1DPRINT,LLRMDI
     &       ,LLVCORR,LLRAD1C,LL1DVEXT,LLFAIL
      
!
! Add pointers to accomodate transition between multiple satellite series, 
! id's and subtypes to ISAT.

      INTEGER :: IDESCRIPTOR(3),ISERIES,ISATID,ISUBTYPE,ICOEF
      
      REAL ZREARTH,ZDTR,ZRTD,ZSATALT,ZRATOE
      DATA ZREARTH/6371.03/ ! radius of earth
      DATA ZDTR/0.0175/,ZRTD/57.2958/ !degres to radians conversion
C     DATA ZSATALT/870.00/ !nominal satellite altitude
      DATA ZSATALT/825.00/ !nominal satellite altitude N15

#include "fcobs.h"
      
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
      LLSSMI = ICDTYPE.EQ.NSSMI
      LLRAD1C= ICDTYPE.EQ.NGTHRB
      LLTOVS = ICDTYPE.EQ.NGTHR1 .OR. ICDTYPE.EQ.NGTHR2


!           1.3   GET ACTUAL SERIES AND SATID NUMBER

      IDESCRIPTOR(1) = MID_LIST(ISAT,1)
      IDESCRIPTOR(2) = MID_LIST(ISAT,2)
      IDESCRIPTOR(3) = MID_LIST(ISAT,3)
      ICOEF          = MID_LIST(ISAT,4)
      ISERIES  = IDESCRIPTOR(1)
      ISATID   = IDESCRIPTOR(2)
      ISUBTYPE = IDESCRIPTOR(3)

!*          1.4   VARQC ON?

      LLITERQC=NITER4D.GE.NITERQC .AND. NITERQC.LE.NITER
     &       .AND. .NOT.LOBSREF .AND. LVARQCG
      LLVARQCR = LVARQC(NVAR(13),NSATEM) .AND. LLITERQC

!*          1.5   SSMI REQUIRES CLOUDS

      IF(LLSSMI .AND. (.NOT.LGPL .OR. .NOT.LGPA)) THEN
        CALL ABOR1(' TOVCLR: CLOUD FIELDS FOR SSMI ARE MISSING ')
      ENDIF

!           1.6   LAT, LONG, TIME and VIEW ANGLE

      LLFAIL=.FALSE.
      DO J = 1,ILGSET
        IABNOB = MABNOB(J,KSET)
        ICURPO = MOBPNT(IABNOB)
        ZLASAT(J) = ROBSAR(ICURPO+NCMLAT)
        ZLOSAT(J) = ROBSAR(ICURPO+NCMLON)

!*      Get view angle for Meteosat and Goes
        SELECT CASE(ISERIES)
        CASE(1)
 
          IF (ISUBTYPE == 3) THEN !generic level-1c radiance data

            IFOVOB(J) = INTREA(ROBSAR(ICURPO+NCMFHL+NCMFOVA))
            ISSIOB(J) = INTREA(ROBSAR(ICURPO+NCMFHL+NCMSSIA))
            ZANG2(J) =  ROBSAR(ICURPO+NCMFHL+NCMSAZA) !with new data

            ZRATOE=(ZSATALT+ZREARTH)/ZREARTH
            IF(ISSIOB(J).EQ.0) THEN ! hirs
              ZANG1(J) = -49.50 + (IFOVOB(J)-1)*1.800
              ZANG2(J) = ABS(ASIN( SIN(ZANG1(J)*ZDTR)*ZRATOE)*ZRTD)
            ELSEIF(ISSIOB(J).EQ.1) THEN !msu
              ZANG1(J) = -47.37 + (IFOVOB(J)-1)*9.474
              ZANG2(J) = ABS(ASIN( SIN(ZANG1(J)*ZDTR)*ZRATOE)*ZRTD)
            ELSEIF(ISSIOB(J).EQ.3) THEN !amsu-a
              ZANG1(J) = -48.333333 + (IFOVOB(J)-1)*3.333333
C             ZANG2(J) = ABS(ASIN( SIN(ZANG1(J)*ZDTR)*ZRATOE)*ZRTD)
            ELSEIF(ISSIOB(J).EQ.4) THEN !amsu-b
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
        
        IDATOB(J) = INTREA(ROBSAR(ICURPO+NCMDAT))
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
     &    ('TOVCLR: UNRECOGNIZED SATELLITE SENSOR INDICATOR')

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

!OCL NOVREC
      DO J = 1,ILGSET
        IABNOB  = MABNOB(J,KSET)
        ICURPO  = MOBPNT(IABNOB)
        IPO     = ICURPO+NCMFHL
        ZLS5(J) = ECLSMA(IABNOB)
        ZAL5(J) = ECALBE(IABNOB)
        IPOSM   = MAPOMM(IABNOB)
        ZTS5(J) = GSSTS(IPOSM)
        ZWS5(J) = GSSWS(IPOSM)
        ZSN5(J) = GSSSN(IPOSM)

        IF(LTOVSCV .AND. LLRAD1C) THEN
          IF(LSCREEN) THEN
            IF(ZTS5(J).LT.RTFREEZ) THEN
              ZTSER=TVTSBGE_ICE
            ELSE
              ZTSER=TVTSBGE_SEA+ZLS5(J)*(TVTSBGE_LAND-TVTSBGE_SEA)
            ENDIF
            ROBSAR(IPO+NCM1BCP13A)=ZTSER
          ELSEIF(LOBSC1 .OR. LOBSREF) THEN
            ZTS5(J) = ROBSAR(IPO+NCM1BCP14A)
          ELSE
            ZTS5(J) = TOVSCVX(IPOSM,1)
          ENDIF
          ROBSAR(IPO+NCM1BCP14A)=ZTS5(J)
        ENDIF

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

!*          2.3   CLOUD COVER AND LIQUID WATER CONTENT

      CALL PREINTC(NMXLEN,KSET,ZCLWF5,ZCIWF5,ZCCF5)

!           2.4   COPE WITH Q NEGATIVE

      CALL QNEGLIM(ZQF5(1,1),1,NMXLEN,1,NFLEVG,1,ILGSET,1,NFLEVG)

!*          2.6   PREPARE THE ARRAY CONTAINING THE PRESSURE LEVELS TO
!*                INTERPOLATE TO. STRAIGHT COPY OF VALUES SET UP IN
!*                RADPRE.
!*                REMEMBER WHICH LEVELS ARE ABOVE MODEL TOP

      IF( .NOT. LLSSMI) THEN
        IF(NLSAT.GT.NMXNVO) THEN
          WRITE(NULERR,*) ' NLSAT: ',NLSAT,' NMXNVO: ',NMXNVO
          CALL ABOR1('TOVCLR: INCORRECT DIMENSION, NLSAT>NMXNVO')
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
     &   ZOROG5,
     &   ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,
     &   ZBID,ZBID,ZTF5,ZQF5,ZO3F5,
     &   ZTSTAR5,ZT05,ZLNPR5,ZALPH5,
     &   ZBID,ZBID,ZTPP5,ZBID,ZBID,ZQPP5,ZBID,ZO3PP5,ZBID)

        IF(.NOT.LGSMO3) THEN
          DO JLEV = 1,NLSAT
            DO JOBS = 1,ILGSET
              ZO3PP5(JOBS,JLEV)=O3CLRT(JLEV)
            ENDDO
          ENDDO
        ENDIF


!*          2.10  PERFORM THE POST-PROCESSING OF 2M TEMPERATURE AND HUMIDITY.
!                 WHILE WAITING FOR A MORE POWERFUL PHYSICS:
!                 A)  T2M IS TAKEN EQUAL TO T(NFLEVG): LOWEST MODEL LEVEL,
!                 B) HU2M IS TAKEN EQUAL TO HU(NLSAT): LOWEST TOVS LEVEL.

        DO JOBS = 1,ILGSET
          ZT2M5(JOBS) = ZTF5(JOBS,NFLEVG)
          ZQ2M5(JOBS) = ZQPP5(JOBS,NLSAT)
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
     &             ,ZORDIF,ZTSTAR5,ZT05,ZPS5)

!*          2.11  IF ANY OF THE 43 LEVELS ARE WITHIN 20 MBAR OF THE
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
            IF(ABS(ZDP5).LT.ZPSINFL) THEN
              ZA5=0.5*(1.+SIN(RPI/ZPSINFL*(ZDP5-ZPSINFL*0.5)))
              ZA5=MAX(ZA5,0.0001)
              ZTPP5(JOBS,JLEV)=ZA5*ZTPP5(JOBS,JLEV)
     &         +(1.-ZA5)*ZT2M5(JOBS)
              ZQPP5(JOBS,JLEV)=ZA5*ZQPP5(JOBS,JLEV)
     &         +(1.-ZA5)*ZQ2M5(JOBS)
            ENDIF
          ENDDO
        ENDDO
      ENDIF

!*          2.12  SEARCH CMA FOR RADIANCES AND TCC

      ICOUNTR(:)=0
      ICOUNTTC(:)=0
!     1=hirs, 2=msu, 3=amsu-a/b,  For the Jo-table only.
      ISOBTL(0:4)=(/1,2,1,3,3/)
      OBS_LOOP1: DO JOBS = 1,ILGSET
        IF(LLSSMI) EXIT OBS_LOOP1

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

C       Modify level-1c channel indices based on sensor type
        IF(LLRAD1C) THEN
          DO J=1,ICOUNTR(JOBS)
            IF(ISSIOB(JOBS).EQ.1) ZRCH(JOBS,J)=ZRCH(JOBS,J)+20. !msu
            IF(ISSIOB(JOBS).EQ.3) ZRCH(JOBS,J)=ZRCH(JOBS,J)+27. !amsua
            IF(ISSIOB(JOBS).EQ.4) ZRCH(JOBS,J)=ZRCH(JOBS,J)+42. !amsub
          ENDDO
        ENDIF

!*          2.12.2  Cross check against ICH-list of wanted radiances

        IF(LSCREEN .OR. NUPTRA.EQ.NRESUPD) THEN
          IC=0
          DO J=1,ICOUNTR(JOBS)
            IX=ISRCHEQ(INRCH,ICH,1,NINT(ZRCH(JOBS,J)))
            IF(IX.GT.INRCH) CYCLE
            IC=IC+1
            IPOSR(JOBS,IC)=IPOSR(JOBS,J)
            ZRCH(JOBS,IC)=ZRCH(JOBS,J)
          ENDDO
          ICOUNTR(JOBS)=IC
        ELSE
          DO J=1,ICOUNTR(JOBS)
            IX=ISRCHEQ(INRCH,ICH,1,NINT(ZRCH(JOBS,J)))
            IF(IX.GT.INRCH) THEN
              WRITE(NULERR,*) ' CHANS: ',J,INRCH,(ICH(JCH),JCH=1,INRCH)
     &                       ,' TARGET: ',NINT(ZRCH(JOBS,J))
     &                       ,ROBSAR(ICURPO+NCMLAT)*RDEGREES
     &                       ,ROBSAR(ICURPO+NCMLON)*RDEGREES
     &                       ,' MODE: ',LSCREEN,NUPTRA,NRESUPD
              CALL ABOR1
     &           ('ERROR TOVCLR: UNEXPECTED RAD CHAN NUMBER IN CCMA')
            ENDIF
          ENDDO
        ENDIF

!*          2.12.3  Extract total cloud from CMA
!*                  ZPPC is obs pressure

        IUSECC = NINT(PFJO(2,NSATEM,ISOBT,NVAR(17),IAREA))
        IF(IUSECC.NE.-1) THEN
          CALL EXTPRES(NMXLEN,NMXNVO,JOBS,KSET,NVNUMB(52),ICOUNTTC
     &                ,IPOSCC,ZPPC)
        ENDIF

      ENDDO OBS_LOOP1

!*          2.13  POST-PROCESSING OF TOTAL CLOUD COVER
      IF(.NOT.LLSSMI) THEN
        CALL PPOBSAA(NMXLEN,'TCC',KSET,ICOUNTTC,ZPPC,
     &   ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZCLWF5,ZCIWF5,ZCCF5,
     &   ZBID,ZBID,ZBID,ZTCCPP5)
      ENDIF

!*          2.20  INTERFACE TO ADVAR IN OBSERVATION SCREENING RUN

      IF (LSCREEN) THEN

        IF(LLTOVS) THEN
          OBS_LOOP_S: DO JOBS= 1, ILGSET
            IABNOB = MABNOB(JOBS,KSET)
            ICURPO = MOBPNT(IABNOB)
            IREPLN = INTREA(ROBSAR(ICURPO+NCMRLN))

!*          2.21  SELECTION BASED ON SATELLITE IDENTIFIER
!*                INITIALIZE SOME ARRAYS/COUNTERS

            IMXCH = JPMXCH
            IS    = 1
            ICHOUT(:) = 0
            ICH1D (:) = 0
            ZIN(:)  = RMDI
            ZOUT(:) = RMDI

!*          2.22  FILL THE INPUT ARRAYS WITH MODEL VALUES

            ZU10IN = ZUF5(JOBS,NFLEVG)          ! 10m u-component
            ZV10IN = ZVF5(JOBS,NFLEVG)          ! 10m v-component
            ZPSIN  = ZPRESH5(JOBS,NFLEVG)       ! sfc pressure
            ZTSIN  = ZTS5(JOBS)                 ! sfc temperature
            ZORIN  = ZOROG5(JOBS)/RG            ! orography (in metres)
            ZLSIN  = ZLS5(JOBS)                 ! land/sea mask
            ZT2IN  = ZT2M5(JOBS)                ! T2m
            ZQ2IN  = ZQ2M5(JOBS)                ! Spec.hum. at 2m

!*          2.23  FILL THE ADVAR INPUT ARRAYS WITH OBS. VALUES

            DO JLEV = 1,NLSAT   
              ZTIN  (JLEV) = ZTPP5(JOBS,JLEV)   ! temperature prof
              ZQIN  (JLEV) = ZQPP5(JOBS,JLEV)   ! spec.hum. prof
              ZO3IN (JLEV) = ZO3PP5(JOBS,JLEV)  ! ozone prof
              ZCLAIN(JLEV) = RMDI               ! cloud amount prof
              ZCLQIN(JLEV) = RMDI               ! cloud liq.water prof
            ENDDO

            IFIL = 1
            CALL ADVFL(IDESCRIPTOR,IFIL,JOBS,ZIN,ISATID,IDATOB,ITIMOB,
     &       ZLASAT,ZLOSAT,ICURPO,INCH1D,ICH1D,ZOUT,ZOUTB,ZOUTM,
     &       ZOUTS,ZOUTDZ,INRCH,ICH,ICHOUT)

!*          2.24   INTERFACE FOR ADVAR

            LL1DPRINT = .FALSE.
            LL1DVEXT = STPRE(1) > 100.
            CALL ADVAR(IS,IDESCRIPTOR,ZIN,NLSAT,RADPRE
     &       ,ZTIN   ,ZQIN   ,ZO3IN  ,ZCLAIN ,ZCLQIN
     &       ,ZU10IN ,ZV10IN ,ZPSIN  ,ZTSIN  ,ZT2IN   ,ZQ2IN
     &       ,ZORIN  ,ZLSIN  ,IMXCH  ,ICHOUT ,ZOUTM   ,ZOUTB  
     &       ,ZOUTS  ,INCH1D ,ICH1D  ,ZOUT   ,ZOUTDZ  ,LL1DPRINT
     &       ,LL1DVEXT )

!*          2.25   FEEDBACK ROBSAR WITH (ADVAR) RETRIEVED VALUES

            IFIL = 2
            CALL ADVFL(IDESCRIPTOR,IFIL,JOBS,ZIN,ISATID,IDATOB,ITIMOB,
     &       ZLASAT,ZLOSAT,ICURPO,INCH1D,ICH1D,ZOUT,ZOUTB,ZOUTM,
     &       ZOUTS,ZOUTDZ,INRCH,ICH,ICHOUT)

!*          2.26   CLOSE THE LOOP OVER THE SET OF OBSERVATIONS

          ENDDO OBS_LOOP_S
        ENDIF

!*      2.3    RUN SSMI 1DVAR

        IF(LLSSMI) THEN
          IBUFLEN = JPBUFLEN
          ISSMNCH = JPSSMCH
          IL1DOUT = JPL1DOUT

          DO JOBS= 1, ILGSET
            IABNOB        = MABNOB(JOBS,KSET)
            ICURPO        = MOBPNT(IABNOB)
            ICURPOS(JOBS) = ICURPO
            ZLAT(JOBS)    = ZLASAT(JOBS)*RDEGREES  ! latitude in degrees
            ZLON(JOBS)    = ZLOSAT(JOBS)*RDEGREES  ! longitude in degrees
            ZSU10IN(JOBS) = ZUF5(JOBS,NFLEVG)      ! 10m u-component
            ZSV10IN(JOBS) = ZVF5(JOBS,NFLEVG)      ! 10m v-component
            ZSPSIN(JOBS)  = ZPRESH5(JOBS,NFLEVG)   ! sfc pressure
            ZT2M5(JOBS)   = ZTF5(JOBS,NFLEVG)
            ZQ2M5(JOBS)   = ZQF5(JOBS,NFLEVG)
            DO JLEV = 1,NFLEVG
              ZSTIN  (JOBS,JLEV) = ZTF5(JOBS,JLEV)    ! temperature prof
              ZSQIN  (JOBS,JLEV) = ZQF5(JOBS,JLEV)    ! spec.hum. prof
              ZSCLQIN(JOBS,JLEV) = ZCLWF5(JOBS,JLEV)  ! cloud liq.water prof
            ENDDO
          ENDDO

          IFIL = 1
          CALL DVSFL(IFIL,ILGSET,ICURPOS,ISATID,IDATOB,ITIMOB,
     &     ZLASAT,ZLOSAT,IMODEDV,IOCHANNEL,
     &     IBUFLEN,ZBUFSAT,IDEBUG,
     &     ISSMNCH,ISSMCH,
     &     IRTLEV,ITOPLV,IBOTLV,
     &     ZTBMOD0,ZTBMOD,ZTBBIAS,ZTBSD,
     &     IL1DOUT,Z1DOUT,ZPRESF5)

!*        2.31   INTERFACE FOR SSM/I

          CALL DVSSMI(NMXLEN,ILGSET,ZLAT,ZLON,
     &     ISATID,IMODEDV,IOCHANNEL,IBUFLEN,ZBUFSAT,
     &     NFLEVG,ZPRESF5,ZSTIN,ZSQIN,ZSCLQIN,
     &     ZSU10IN,ZSV10IN,ZSPSIN,ZTS5,ZT2M5,ZQ2M5,
     &     ZLS5,
     &     IDEBUG,RMDI,
     &     ISSMNCH,ISSMCH,
     &     IRTLEV,ITOPLV,IBOTLV,
     &     ZTBMOD0,ZTBMOD,ZTBBIAS,ZTBSD,
     &     IL1DOUT,Z1DOUT)

!*        2.32   FEEDBACK ROBSAR WITH (SSM/I) RETRIEVED VALUES

          IFIL = 2
          CALL DVSFL(IFIL,ILGSET,ICURPOS,ISATID,IDATOB,ITIMOB,
     &     ZLASAT,ZLOSAT,IMODEDV,IOCHANNEL,
     &     IBUFLEN,ZBUFSAT,IDEBUG,
     &     ISSMNCH,ISSMCH,
     &     IRTLEV,ITOPLV,IBOTLV,
     &     ZTBMOD0,ZTBMOD,ZTBBIAS,ZTBSD,
     &     IL1DOUT,Z1DOUT,ZPRESF5)

        ENDIF

        IF(LLRAD1C) THEN
          OBS_LOOP_S1: DO JOBS= 1, ILGSET
            IABNOB = MABNOB(JOBS,KSET)
            ICURPO = MOBPNT(IABNOB)
            IREPLN = INTREA(ROBSAR(ICURPO+NCMRLN))

!*          2.21  SELECTION BASED ON SATELLITE IDENTIFIER
!*          2.21  INITIALIZE SOME ARRAYS/COUNTERS

            IMXCH = JPMXCH
            IS    = 1
            ICHOUT(:) = 0
            ICH1D (:) = 0
            ZIN(:)  = RMDI
            ZOUT(:) = RMDI

!*          2.22  FILL THE INPUT ARRAYS WITH MODEL VALUES

            ZU10IN = ZUF5(JOBS,NFLEVG)          ! 10m u-component
            ZV10IN = ZVF5(JOBS,NFLEVG)          ! 10m v-component
            ZPSIN  = ZPRESH5(JOBS,NFLEVG)       ! sfc pressure
            ZTSIN  = ZTS5(JOBS)                 ! sfc temperature
            ZORIN  = ZOROG5(JOBS)/RG            ! orography (in metres)
            ZLSIN  = ZLS5(JOBS)                 ! land/sea mask
            ZT2IN  = ZT2M5(JOBS)                ! T2m
            ZQ2IN  = ZQ2M5(JOBS)                ! Spec.hum. at 2m

            DO JLEV = 1,NLSAT   
              ZTIN  (JLEV) = ZTPP5(JOBS,JLEV)   ! temperature prof
              ZQIN  (JLEV) = ZQPP5(JOBS,JLEV)   ! spec.hum. prof
            ENDDO

C            Estimate (and load into ROBSAR) bias/sdev 
C            -----------------------------------------
             ZLAT=ZLASAT(JOBS)*RDEGREES
             ZLON=ZLOSAT(JOBS)*RDEGREES
             CALL RAD1COBE(ICURPO,ISERIES,ISATID,ISUBTYPE,
     &           IDATOB(JOBS),ZLAT,ISSIOB(JOBS),IFOVOB(JOBS),
     &           ZTIN  ,ZQIN  ,ZTSIN  ,PRED)

C            Estimate (and load into ROBSAR) surface emissivity values
C            ---------------------------------------------------------
             CALL RAD1CEMIS(ICURPO,ISSIOB(JOBS),ZANG1(JOBS),ZANG2(JOBS),
     &            ZUF5(JOBS,NFLEVG),ZVF5(JOBS,NFLEVG),ZLS5(JOBS),
     &            ZTS5(JOBS),ZSN5(JOBS),ZWS5(JOBS))

C            Load into ROBSAR other (non observed) variables for FEEDBACK
C            ------------------------------------------------------------
             IPO = ICURPO+NCMFHL
             ROBSAR(IPO+NCM1BCP1A) = ZLS5(JOBS)     
             IF(ZORIN.LT.10000.)THEN     
               ROBSAR(IPO+NCM1BCP2A) = MAX(ZORIN,0.0)          
             ENDIF
             ROBSAR(IPO+NCM1BCP3A) = ZTS5(JOBS)          
             ROBSAR(IPO+NCM1BCP4A) = MIN(ZSN5(JOBS),10.)          
             ROBSAR(IPO+NCM1BCP5A) = 0.0                                   
             ROBSAR(IPO+NCM1BCP6A) = ZT2M5(JOBS)          
             ROBSAR(IPO+NCM1BCP7A) = ZAL5(JOBS)         
             ROBSAR(IPO+NCM1BCP8A) = SQRT(ZUF5(JOBS,NFLEVG)**2+
     &                   ZVF5(JOBS,NFLEVG)**2)         
             ROBSAR(IPO+NCM1BCP9A) = PRED(1,1)            
             ROBSAR(IPO+NCM1BCP10A)= PRED(2,1)            
             ROBSAR(IPO+NCM1BCP11A)= PRED(3,1)            
             ROBSAR(IPO+NCM1BCP12A)= PRED(4,1)            
          
          ENDDO OBS_LOOP_S1
        ENDIF

!*        2.33   END OF SCREENING PART

      ENDIF
!*
! -----------------------------------------------------------------

!*       3. CALL OF RADTR WHICH IS THE INTERFACE ROUTINE TO THE
!*          RADIATIVE TRANSFER MODEL COMPUTING THE RADIANCES ZRADM5
!           -------------------------------------------------------

!           3.1   EXTRACT 1D-VAR TS AND STRATOSPHERIC TEMPERATURE
!                 FROM OPTIONAL PART OF CMA HEADER

      IF(LLTOVS .OR. LLRAD1C) THEN

        IF(LLRAD1C) THEN

          ZEM5(1:ILGSET,:)=1.
          LLRMDI =.FALSE.
          DO JOBS = 1,ILGSET
            IABNOB = MABNOB(JOBS,KSET)
            ICURPO = MOBPNT(IABNOB)
            IPO = ICURPO+NCMFHL
            DO JLEV = 1,INLAMTOP
              ZTPP5(JOBS,JLEV)=273.0 !dummy strat, if needed
            ENDDO
            DO J=1,ICOUNTR(JOBS)
              ZEM5(JOBS,J)=ROBSAR(IPOSR(JOBS,J)+NCMPER) !use NCMPER slot
              LLRMDI=LLRMDI .OR. ZEM5(JOBS,J).EQ.RMDI
            ENDDO
            ZOZON5(JOBS)= 347.0
            ZCLDP5(JOBS)= 500.0
            ZCLDA5(JOBS)= 0.0
          ENDDO
          IF(LLRMDI) CALL ABOR1('TOVCLR: LEVEL-1C PRESET INFO MISSING')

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
            ENDDO
            ZTS5(JOBS)=ROBSAR(IPO+NCM11DS+NCM1DAST-1)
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
          IF(LLRMDI) CALL ABOR1('TOVCLR: 1D-VAR INFO MISSING')
 
        ENDIF

        CALL RADTR(
     &             ZLASAT,ZLOSAT,ZANG2,ITIMOB,
     &             ICOEF,ICOUNTR,ZRCH,
     &             NMXLEN,ILGSET,
     &             ZTPP5,ZQPP5,ZO3PP5,ZPS5,ZTS5,ZOROG5,ZLS5,
     &             ZAL5,ZSN5,ZWS5,ZT2M5,ZQ2M5,
     &             ZEM5,ZOZON5,ZCLDP5,ZCLDA5,
     &             ZRADM5)

      ENDIF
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
     &              ZRADM5,ZRADM5,ZPRESH5,ISIMTY)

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

!*             4.1.5  CLOUD DEPARTURES

        IF(ICOUNTTC(JOBS).EQ.1) THEN
          ICOUNT=0
          IUSECC = NINT(PFJO(2,NSATEM,ISOBT,NVAR(17),IAREA))
          CALL DEPART(NMXLEN,NMXNVO,1,
     &                IUSECC,JOBS,KSET,ICOUNT,ICOUNTTC,IPOSCC,
     &                NVAR(17),ZDEPC,ZSTDEVC,ZAQCC,ZLQCC,ZPPC,ZPPC,
     &                ZTCCPP5,ZTCCPP5,ZPRESH5,ISIMTY)
        ELSEIF(ICOUNTTC(JOBS).NE.0) THEN
          CALL ABOR1('ERROR TOVCLR: MORE THAN ONE TCC NOT ALLOWED')
        ENDIF

      ENDDO OBS_LOOP2

!     ------------------------------------------------------------------

!*       5. TOVS DATA MAY CONTAIN THICKNESS AND PWC DATA, TOO.

      IF (LECMWF) CALL SATEM(KSET,PFJO)

!     ------------------------------------------------------------------


      RETURN
      END SUBROUTINE TOVCLR
