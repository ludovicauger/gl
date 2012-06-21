      SUBROUTINE DEFMKCMA

!**** SUBROUTINE DEFMKCMA - DEFINE CONTROL PARAMETERS FOR MAKE CMA

!        D. VASILJEVIC  ECMWF     22/2/94

!     PURPOSE
!     -------

!        DEFINE MAKE CMA RUN CONTROL PARAMETERS

!**   INTERFACE
!     ---------

!        DEFMKCMA IS CALLED FROM

!     METHOD
!     ------

!        DEFAULT VALUES ARE ASSIGNED TO THE MAKE CMA RUN CONTROL
!     PARAMETERS. NAMELIST(S) ARE THEN READ, PERMITTING THE USER
!     TO OVERRIDE THE DEFAULTS. THE NAMELIST VALUES ARE THEN CHECKED
!     FOR CONSISTENCY.

!     EXTERNALS
!     ---------

!        ENDRUN - ERROR EXIT ROUTINE

!-----------------------------------------------------------------------


      USE PARCMA   , ONLY : JPMXOCT
      USE YOMCMA   , ONLY : NMXDEP   ,NMXUPD   ,NODEPT   ,NRESUPD  ,
     &            NO1DVLV  ,NO1DVVA  ,NO1DVSLV ,NO1DVLVA ,NO1DVVAA ,
     &            NO1DVSLVA,NO1DVLVS ,NO1DVVAS ,NO1DSLVS ,NOMODLV  ,
     &            NOMODUV  ,NOMODSV  ,LICMAMER ,LOCMAMER ,LMODPRF  ,
     &            LMPSYNOP ,LMPAIREP ,LMPSATOB ,LMPDRIBU ,LMPTEMP  ,
     &            LMPPILOT ,LMPSATEM ,LMPPAOB  ,LMPSCAT  ,LMPRRAWR ,
     &            LTOVSOH  ,LTOPASS  ,LTO1DVA  ,LTO1DSL  ,LTO1DUL  ,
     &            LTOBICO  ,LSSMIOH  ,LSSPASS  ,LSS1DVA  ,LSS1DSL  ,
     &            LSS1DUL  ,LATOVOH  ,LATPASS  ,LAT1DVA  ,LAT1DSL  ,
     &            LAT1DUL  ,LATBICO
      USE YOMOCMA  , ONLY : LOCMAF   ,LIOCMMER ,LOOCMMER ,LOCM2NCM
      USE PARBUFR  , ONLY : JPMXBST
      USE COMBUFR  , ONLY : LCONVF   ,LTOVSF   ,LATOVF   ,LSCATF   ,
     &            LSSMIF   ,LGEOSF   ,LAUXBF   ,LFDBBF   ,LTEMBF   ,
     &            LBUFRFC  ,LBIGVALU ,LSPEEDUP ,LBOPRPRO ,LIBUFMER ,
     &            LOBUFMER ,LBSSPLIT ,LBSCOMPR ,LHATBUEN ,LBFCFAIL ,
     &            LBIGVALUE
      USE YOMSIM   , ONLY : LSIMULF  ,LISIMMER
      USE YOMGLP   , ONLY : L3DVAR   ,L3DFGAT  ,LINCREM  ,LCANARI  ,
     &            LSYNOP   ,LCD011   ,LCD014   ,LCD021   ,LCD022   ,
     &            LCD023   ,LCD024   ,LAIREP   ,LCD041   ,LCD141   ,
     &            LCD142   ,LCD144   ,LCD145   ,LCD241   ,LSATOB   ,
     &            LCD088   ,LCD089   ,LCD090   ,LCD188   ,LODRIBU  ,
     &            LCD063   ,
     &            LCD064   ,LCD165   ,LCD160   ,LTEMP    ,LCD035   ,
     &            LCD036   ,LCD037   ,LCD135   ,LCD137   ,LCD039   ,
     &            LCD040   ,LOPILOT  ,LCD032   ,LCD033   ,LCD034   ,
     &            LSATEM   ,LCD086   ,LCD186   ,LCD185   ,LCD184   ,
     &            LCD200   ,LCD201   ,LCD202   ,LCD210   ,LCD211   ,
     &            LCD212   ,LCD215   ,LOPAOB   ,LCD180   ,LSCATT   ,
     &            LCD008   ,LCD122   ,LCD210SC ,LRARAD   ,LCD001   ,
     &            LBOTLSUR ,LBLSSTSY ,LBLSSTH1 ,LBLSSTSA ,LBLSSTH2 ,
     &            LBLSSTAS ,LBLSSTH3 ,LBOTSSUR ,LBSSSTD1 ,LBSSSTAS ,
     &            LBSSSTRS ,LBSSSTS1 ,LBSSSTS2 ,LBSSSTD2 ,LBSSSTD3 ,
     &            LBOTUPAS ,LBUSSTPI ,LBUSSTPS ,LBUSSTWP ,LBUSSTTS ,
     &            LBUSSTTD ,LBUSSTTM ,LBUSSTTE ,LBOTSATS ,LBSSTHT1 ,
     &            LBSSTHT2 ,LBSSTHT3 ,LBSSTHT4 ,LBSSTPAO ,LBSSTSLT ,
     &            LBSSTSPW ,LBSSTSHT ,LBSSTSME ,LBSSTTLT ,LBSSTTPW
      USE YOMGLP   , ONLY :
     &            LBSSTTHT ,LBSSTTME ,LBOTAIRE ,LBAISTAI ,LBAISTCO ,
     &            LBAISTAM ,LBAISTAC ,LBOTSATO ,LBSOSTTW ,LBSOSTWO ,
     &            LBSOSTT1 ,LBSOSTT2 ,LBSOST86 ,LBSOST87 ,LBOTERS1 ,
     &            LBERST01 ,LBSSTHT5 ,LBSSSTTR ,LBSSSTTI ,
     &            LBERST02 ,LBERST03 ,LBOTPAOB ,LBPAST01 ,LBUSSTTR ,
     &            LBUSSTRS ,
     &            NANDAT   ,
     &            NANTIM   ,NANCDY   ,NANHOU   ,NANMIN   ,NTBMAR   ,
     &            NTFMAR   ,N4DMIN   ,NMX6HTSL ,NMXBFPTS ,NMXSFPTS ,
     &            NMXCFPTS ,NMXTSL   ,NMXCMA   ,NMXBF    ,NO6HTSL  ,
     &            NOBFPTS  ,NOSFPTS  ,NOCFPTS  ,NOTSL    ,NOCMA    ,
     &            NOBF     ,NTIMSL   ,NCENDA   ,NCENHO   ,OBNLAT   ,
     &            OBSLAT   ,OBWLON   ,OBELON   ,EXNLAT   ,EXSLAT   ,
     &            EXWLON   ,EXELON
      USE YOMMKCMA , ONLY : LNOEDGES ,LSURPR   ,LZTCONS  ,LSPEHUM  ,
     &            LQERRFRH ,LQERRFT  ,LQERRFP  ,LTENDCOR ,LERRPERS ,
     &            LBIASCV  ,LTBIASC  ,LHBIASC  ,LBIASCVO ,
     &            LIFDBACK ,LIFSCOMM ,LAMRDBQC ,
     &            LSCATINT ,LSINOSOL ,LSCATTHI ,
     &            LTOTSCTH ,NMKCMVSE ,NBUFRVSE ,NTHINSCA ,NOSORTSL
      USE PARDIA   , ONLY : JPMXSRLL
      USE COMDIA   , ONLY : LOPRCMA  ,LOPRBUFR ,LDATCO   ,LCONVER  ,
     &            LCONTEP  ,LRMS     ,RDINLAT  ,RDISLAT  ,RDIWLON  ,
     &            RDIELON  ,NOCTRQ   ,NBURAN1  ,NBURAN2  ,NSKIPBR
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
#include "nammkcma.h"

!*       1.        MAKE CMA: DEFINE DEFAULT VALUES
!                  -------------------------------

      ZEPSMAC=1.E-10

!*          1.1    RUN MODE DEFINITION

      L3DVAR  =.TRUE.
      L3DFGAT =.FALSE.
      LINCREM =.TRUE.
      LCANARI =.FALSE.
      LNOEDGES=.FALSE.

      NCENDA   =  0
      NCENHO   =  4
      NTIMSL   =  7

      NTBMAR   =-180
      NTFMAR   = 180
      N4DMIN   =  0

      NO6HTSL  =  1
      NOBFPTS  =  7
      NOSFPTS  =  1
      NOCFPTS  =  1
      NOTSL    =  1
      NOCMA    =  1
      NOBF     =  1

!*          1.2    OBS. INPUT DEFINITION

      LCONVF (  1)  =.TRUE.
      LTOVSF (  1)  =.TRUE.
      LATOVF (  1)  =.TRUE. 
      LSCATF (  1)  =.TRUE.
      LSSMIF (  1)  =.TRUE.
      LGEOSF (  1)  =.FALSE.
      LAUXBF (  1)  =.FALSE.
      LSIMULF(  1)  =.FALSE.
      DO JBF = 2 , NMX6HTSL
        LCONVF (JBF)  =.FALSE.
        LTOVSF (JBF)  =.FALSE.
        LATOVF (JBF)  =.FALSE.
        LSCATF (JBF)  =.FALSE.
        LSSMIF (JBF)  =.FALSE.
        LGEOSF (JBF)  =.FALSE.
        LAUXBF (JBF)  =.FALSE.
        LSIMULF(JBF)  =.FALSE.
      ENDDO
      LFDBBF  =.TRUE. 
      LTEMBF  =.TRUE. 
      LOCMAF  =.FALSE.

!*          1.3    OBS. PARAMETERS CONVERSION

      LSURPR  =.TRUE.
      LZTCONS =.TRUE.
      LSPEHUM =.TRUE.
      LQERRFRH=.TRUE.
      LQERRFT =.FALSE.
      LQERRFP =.FALSE.

!*          1.4    SWITCHES TO DETERMINE WHICH BUFR OBS./CODE TYPES
!                  TO EXTRACT


!*          1.4.1  LAND SURFACE

      LBOTLSUR = .TRUE.
      LBLSSTSY = .TRUE.
      LBLSSTH1 = .TRUE.
      LBLSSTSA = .TRUE.
      LBLSSTH2 = .TRUE.
      LBLSSTAS = .TRUE.
      LBLSSTH3 = .TRUE.

!*          1.4.2  SEA SURFACE

      LBOTSSUR = .TRUE.
      LBSSSTD1 = .TRUE.
      LBSSSTAS = .TRUE.
      LBSSSTRS = .TRUE.
      LBSSSTS1 = .TRUE.
      LBSSSTS2 = .TRUE.
      LBSSSTD2 = .TRUE.
      LBSSSTD3 = .TRUE.

!*          1.4.3  UPPERAIR SOUNDINGS

      LBOTUPAS = .TRUE.
      LBUSSTPI = .TRUE.
      LBUSSTPS = .TRUE.
      LBUSSTWP = .TRUE.
      LBUSSTTS = .TRUE.
      LBUSSTTD = .TRUE.
      LBUSSTTM = .TRUE.
      LBUSSTTE = .TRUE.
      LBUSSTTR = .TRUE.
      LBUSSTRS = .FALSE.

!*          1.4.4  SATELLITE SOUNDINGS

      LBOTSATS = .TRUE.
      LBSSTHT1 = .TRUE.
      LBSSTHT2 = .TRUE.
      LBSSTHT3 = .TRUE.
      LBSSTHT4 = .TRUE.
      LBSSTHT5 = .TRUE.
      LBSSSTTR = .TRUE.
      LBSSSTTI = .TRUE.
      LBSSTPAO = .TRUE.
      LBSSTSLT = .TRUE.
      LBSSTSPW = .TRUE.
      LBSSTSHT = .TRUE.
      LBSSTSME = .TRUE.
      LBSSTTLT = .TRUE.
      LBSSTTPW = .TRUE.
      LBSSTTHT = .TRUE.
      LBSSTTME = .TRUE.

!*          1.4.5  AIREPS

      LBOTAIRE = .TRUE.
      LBAISTAI = .TRUE.
      LBAISTCO = .TRUE.
      LBAISTAM = .TRUE.
      LBAISTAC = .TRUE.

!*          1.4.6  SATOBS

      LBOTSATO = .TRUE.
      LBSOSTTW = .TRUE.
      LBSOSTWO = .TRUE.
      LBSOSTT1 = .FALSE.
      LBSOSTT2 = .FALSE.
      LBSOST86 = .TRUE.
      LBSOST87 = .TRUE.

!*          1.4.7  ERS1/SSMI

      LBOTERS1 = .TRUE.
      LBERST01 = .TRUE.
      LBERST02 = .TRUE.
      LBERST03 = .TRUE.

!*          1.4.8  PAOB

      LBOTPAOB = .TRUE.
      LBPAST01 = .TRUE.

!*          1.5    SWITCHES TO DETERMINE WHICH CMA OBS./CODE TYPES
!                  TO EXTRACT


!*          1.5.1  OBS. TYPE SYNOP AND ITS CODE TYPES

      LSYNOP  =.TRUE.
      LCD011  =.TRUE.
      LCD014  =.TRUE.
      LCD021  =.TRUE.
      LCD022  =.TRUE.
      LCD023  =.TRUE.
      LCD024  =.TRUE.

!*          1.5.2  OBS. TYPE AIREP AND ITS CODE TYPES

      LAIREP  =.TRUE.
      LCD041  =.TRUE.
      LCD141  =.TRUE.
      LCD142  =.TRUE.
      LCD144  =.TRUE.
      LCD145  =.TRUE.
      LCD241  =.TRUE.

!*          1.5.3  OBS. TYPE SATOB AND ITS CODE TYPES

      LSATOB  =.TRUE.
      LCD088  =.TRUE.
      LCD089  =.TRUE.
      LCD090  =.TRUE.
      LCD188  =.FALSE.

!*          1.5.4  OBS. TYPE DRIBU AND ITS CODE TYPES

      LODRIBU =.TRUE.
      LCD063  =.TRUE.
      LCD064  =.TRUE.
      LCD165  =.TRUE.
      LCD160  =.FALSE.

!*          1.5.5  OBS. TYPE TEMP AND ITS CODE TYPES

      LTEMP   =.TRUE.
      LCD035  =.TRUE.
      LCD036  =.TRUE.
      LCD037  =.TRUE.
      LCD135  =.TRUE.
      LCD039  =.TRUE.
      LCD040  =.TRUE.
      LCD137  =.FALSE.

!*          1.5.6  OBS. TYPE PILOT AND ITS CODE TYPES

      LOPILOT =.TRUE.
      LCD032  =.TRUE.
      LCD033  =.TRUE.
      LCD034  =.TRUE.

!*          1.5.7  OBS. TYPE SATEM AND ITS CODE TYPES

      LSATEM  =.TRUE.
      LCD086  =.TRUE.
      LCD186  =.TRUE.
      LCD185  =.FALSE.
      LCD184  =.FALSE.
      LCD200  =.FALSE.
      LCD201  =.FALSE.
      LCD202  =.FALSE.
      LCD210  =.TRUE.
      LCD211  =.TRUE.
      LCD212  =.TRUE.
      LCD215  =.TRUE.

!*          1.5.8  OBS. TYPE PAOB AND ITS CODE TYPES

      LOPAOB  =.TRUE.
      LCD180  =.TRUE.

!*          1.5.9  OBS. TYPE SCAT AND ITS CODE TYPES

      LSCATT  =.TRUE.
      LCD008  =.TRUE.
      LCD122  =.TRUE.
      LCD210SC=.TRUE.

!*          1.5.10 OBS. TYPE RAW RADIANCE AND ITS CODE TYPES

      LRARAD  =.FALSE.
      LCD001  =.FALSE.

!*          1.6    DATA EXCLUSION AREA
!                  (COUPLED WITH OBS. TYPE SWITCHES)

      EXNLAT=  90.
      EXSLAT= -90.
      EXWLON=-180.
      EXELON= 180.

!*          1.7    OBSERVATION EXTRACTION AREA

      OBNLAT=  90.
      OBSLAT= -90.
      OBWLON=-180.
      OBELON= 180.

!*          1.8    DIAGNOSTICS REQUESTED?

      LDATCO  =.FALSE.
      LCONVER =.FALSE.
      LCONTEP =.FALSE.
      LRMS    =.FALSE.
      LOPRBUFR=.FALSE.
      LOPRCMA =.FALSE.
      LSINOSOL=.FALSE.
      RDINLAT =999.
      RDISLAT =999.
      RDIWLON =999.
      RDIELON =999.
      NOCTRQ  =999
      NBURAN1  =       0
      NBURAN2  =       0
      DO JSET = 1 , JPMXSRLL
        NSKIPBR(JSET) = 0
      ENDDO

!*          1.9    TIME SLOT PARAMETERS

      NCENDA=0
      NCENHO=4
      NTIMSL=7
!*    NUMTIM=1
      NCMNUM=1

!*          1.10   NO. OF UPDATES, ADDITIONAL DEPARTURES, 1D
!                  VAR LEVELS/VARIABLES, MODEL PROFILE RELEATED PAR.

      NODEPT   =  1
      NRESUPD  =  1
      NO1DVLV  = 43
      NO1DVVA  =  7
      NO1DVSLV = 16

      NO1DVLVA = 43
      NO1DVVAA =  7
      NO1DVSLVA= 16

      NO1DVLVS = 40
      NO1DVVAS =  7
      NO1DSLVS = 15

      LMODPRF = .FALSE.
      NOMODLV = 31
      NOMODUV =  4
      NOMODSV = 15
      LMPSYNOP= .FALSE.
      LMPAIREP= .FALSE.
      LMPSATOB= .FALSE.
      LMPDRIBU= .FALSE.
      LMPTEMP = .FALSE.
      LMPPILOT= .FALSE.
      LMPSATEM= .FALSE.
      LMPPAOB = .FALSE.
      LMPSCAT = .FALSE.
      LMPRRAWR= .FALSE.

      LTOVSOH = .TRUE.
      LTOPASS = .TRUE.
      LTO1DVA = .TRUE.
      LTO1DSL = .TRUE.
      LTO1DUL = .TRUE.
      LTOBICO = .TRUE.
      LSSMIOH = .TRUE.
      LSSPASS = .TRUE.
      LSS1DVA = .TRUE.
      LSS1DSL = .TRUE.
      LSS1DUL = .TRUE.
      LATOVOH = .TRUE. 
      LATPASS = .TRUE.
      LAT1DVA = .FALSE.
      LAT1DSL = .FALSE.
      LAT1DUL = .FALSE.
      LATBICO = .TRUE.

!*          1.11   ANALYSIS DATE/TIME

      NANDAT = 999999
      NANTIM = 999999

!*          1.12   DEPARTURE LIST

!     NDEPLISL=639
!     DO 1121 JDEPL = 0,NDEPLISL
!     NDEPLIST(JDEPL) = 0
!1121 CONTINUE

!*          1.13   FEEDBACK INITIALISATION

      LIFDBACK = .TRUE.

!*          1.14   PRESSURE TENDENCY CORRECTION AND
!                  PERSISTENCE ERROR SWITCH

      LTENDCOR = .FALSE.
      LERRPERS = .TRUE.
      LBIASCV  = .FALSE.
      LTBIASC  = .FALSE.
      LHBIASC  = .FALSE.
      LBIASCVO = .TRUE.

!*          1.15   BUFR FORMAT CHECKING

      LBUFRFC  = .TRUE.
      LBFCFAIL = .TRUE.
      LBIGVALU = .FALSE.
      LBIGVALUE= .FALSE.
      LSPEEDUP = .TRUE.
      LBSSPLIT = .FALSE.
      LBSCOMPR = .FALSE.
      LHATBUEN = .TRUE.
      LBOPRPRO = .FALSE.
      LAMRDBQC = .FALSE.

!*          1.16   CMA/SIM./BUFR OBS. MEMORY RESIDENT

      LISIMMER= .FALSE.
      LICMAMER= .FALSE.
      LIOCMMER= .FALSE.
      LIBUFMER= .FALSE.
      LOCMAMER= .FALSE.
      LOOCMMER= .FALSE.
      LOBUFMER= .FALSE.

!*          1.17   SCAT. INTERFACE

      LSCATINT= .TRUE.
      LSINOSOL= .FALSE.
      LSCATTHI= .TRUE.
      LTOTSCTH= .FALSE.
      NTHINSCA= 4

!*          1.18   OLD TO NEW CMA CONVERSION

      LOCM2NCM= .FALSE.

!*          1.19   IFS COMMUNICATION FILE CREATION

      LIFSCOMM= .FALSE.

!*          1.20   NUMBER OF TIME SLOTS IN 4DVAR OBS. SORTING

      NOSORTSL= 1
!*
!-----------------------------------------------------------------------

!        2.        CMA VARIABLE SELECTION
!                  ----------------------


!*          2.1    SYNOP

      IOBTYP = 1

!*          2.1.1  10m U COMPONENT

      DO JCT = 1 , JPMXOCT
        NMKCMVSE( 56,JCT,IOBTYP) = 1
      ENDDO

!*          2.1.2  10m V COMPONENT

      DO JCT = 1 , JPMXOCT
        NMKCMVSE( 57,JCT,IOBTYP) = 1
      ENDDO

!*          2.1.3  2m TEMPERATURE

      DO JCT = 1 , JPMXOCT
        NMKCMVSE( 10,JCT,IOBTYP) = 1
      ENDDO

!*          2.1.4  GEOPOTENTIAL

      DO JCT = 1 , JPMXOCT
        NMKCMVSE(  3,JCT,IOBTYP) = 1
      ENDDO

!*          2.1.5  PRESSURE

      DO JCT = 1 , JPMXOCT
        NMKCMVSE( 47,JCT,IOBTYP) = 1
      ENDDO

!*          2.1.6  REL. HUMIDITY

      DO JCT = 1 , JPMXOCT
        NMKCMVSE(  7,JCT,IOBTYP) = 1
      ENDDO

!*          2.1.7  DEW POINT

      DO JCT = 1 , JPMXOCT
        NMKCMVSE( 11,JCT,IOBTYP) = 1
      ENDDO

!*          2.1.8  PRESSURE TENDENCY

      DO JCT = 1 , JPMXOCT
        NMKCMVSE( 13,JCT,IOBTYP) = 1
      ENDDO

!*          2.1.9  SHIP SPEED/DIRECTION

      DO JCT = 1 , JPMXOCT
        NMKCMVSE( 36,JCT,IOBTYP) = 1
        NMKCMVSE( 37,JCT,IOBTYP) = 1
      ENDDO

!*          2.1.10 SNOW

      DO JCT = 1 , JPMXOCT
        NMKCMVSE( 25,JCT,IOBTYP) = 1
        NMKCMVSE( 46,JCT,IOBTYP) = 1
      ENDDO

!*          2.1.11 RAIN

      DO JCT = 1 , JPMXOCT
        NMKCMVSE( 33,JCT,IOBTYP) = 1
        NMKCMVSE( 34,JCT,IOBTYP) = 1
      ENDDO

!*          2.2    AIREP

      IOBTYP = 2

!*          2.2.1  U COMPONENT

      DO JCT = 1 , JPMXOCT
        NMKCMVSE(  1,JCT,IOBTYP) = 1
      ENDDO

!*          2.2.2  V COMPONENT

      DO JCT = 1 , JPMXOCT
        NMKCMVSE(  2,JCT,IOBTYP) = 1
      ENDDO

!*          2.2.3  TEMPERATURE

      DO JCT = 1 , JPMXOCT
        NMKCMVSE(  8,JCT,IOBTYP) = 1
      ENDDO

!*          2.3    SATOB

      IOBTYP = 3

!*          2.3.1  U COMPONENT

      DO JCT = 1 , JPMXOCT
        NMKCMVSE(  1,JCT,IOBTYP) = 1
      ENDDO

!*          2.3.2  V COMPONENT

      DO JCT = 1 , JPMXOCT
        NMKCMVSE(  2,JCT,IOBTYP) = 1
      ENDDO

!*          2.3.3  TEMPERATURE

      DO JCT = 1 , JPMXOCT
        NMKCMVSE(  8,JCT,IOBTYP) = 0
      ENDDO

!*          2.4    DRIBU

      IOBTYP = 4

!*          2.4.1  10m U COMPONENT

      DO JCT = 1 , JPMXOCT
        NMKCMVSE( 56,JCT,IOBTYP) = 1
      ENDDO

!*          2.4.2  10m V COMPONENT

      DO JCT = 1 , JPMXOCT
        NMKCMVSE( 57,JCT,IOBTYP) = 1
      ENDDO

!*          2.4.3  2m TEMPERATURE

      DO JCT = 1 , JPMXOCT
        NMKCMVSE( 10,JCT,IOBTYP) = 1
      ENDDO

!*          2.4.4  GEOPOTENTIAL

      DO JCT = 1 , JPMXOCT
        NMKCMVSE(  3,JCT,IOBTYP) = 1
      ENDDO

!*          2.4.5  PRESSURE

      DO JCT = 1 , JPMXOCT
        NMKCMVSE( 47,JCT,IOBTYP) = 1
      ENDDO

!*          2.5    TEMP

      IOBTYP = 5

!*          2.5.1  U COMPONENT

      DO JCT = 1 , JPMXOCT
        NMKCMVSE(  1,JCT,IOBTYP) = 1
      ENDDO

!*          2.5.2  V COMPONENT

      DO JCT = 1 , JPMXOCT
        NMKCMVSE(  2,JCT,IOBTYP) = 1
      ENDDO

!*          2.5.3  GEOPOTENTIAL

      DO JCT = 1 , JPMXOCT
        NMKCMVSE(  3,JCT,IOBTYP) = 1
      ENDDO

!*          2.5.4  TEMPERATURE

      DO JCT = 1 , JPMXOCT
        NMKCMVSE(  8,JCT,IOBTYP) = 1
      ENDDO

!*          2.5.5  DEW POINT

      DO JCT = 1 , JPMXOCT
        NMKCMVSE(  9,JCT,IOBTYP) = 1
      ENDDO
      NMKCMVSE(  9,  4,IOBTYP) = 0

!*          2.5.6  RH

      DO JCT = 1 , JPMXOCT
        NMKCMVSE(  5,JCT,IOBTYP) = 1
      ENDDO
      NMKCMVSE(  5,  4,IOBTYP) = 0

!*          2.5.7  Q

      DO JCT = 1 , JPMXOCT
        NMKCMVSE( 63,JCT,IOBTYP) = 1
      ENDDO
      NMKCMVSE( 63,  4,IOBTYP) = 0

!*          2.6    PILOT

      IOBTYP = 6

!*          2.6.1  U COMPONENT

      DO JCT = 1 , JPMXOCT
        NMKCMVSE(  1,JCT,IOBTYP) = 1
      ENDDO

!*          2.6.2  V COMPONENT

      DO JCT = 1 , JPMXOCT
        NMKCMVSE(  2,JCT,IOBTYP) = 1
      ENDDO

!*          2.6.3  GEOPOTENTIAL

      DO JCT = 1 , JPMXOCT
        NMKCMVSE(  3,JCT,IOBTYP) = 1
      ENDDO

!*          2.7    SATEM

      IOBTYP = 7

!*          2.7.1  VIRTUAL TEMPERATURE

!     DO 2711 JCT = 1 , JPMXOCT
      NMKCMVSE(  8,  1,IOBTYP) = 1
      NMKCMVSE(  8,  2,IOBTYP) = 1
      NMKCMVSE(  8,  8,IOBTYP) = 1
      NMKCMVSE(  8,  9,IOBTYP) = 1
      NMKCMVSE(  8, 10,IOBTYP) = 1
!2711 CONTINUE

!*          2.7.2  THICKNESS

!     DO 2721 JCT = 1 , JPMXOCT
      NMKCMVSE(  4,  1,IOBTYP) = 1
      NMKCMVSE(  4,  2,IOBTYP) = 1
      NMKCMVSE(  4,  8,IOBTYP) = 1
      NMKCMVSE(  4,  9,IOBTYP) = 1
      NMKCMVSE(  4, 10,IOBTYP) = 1
!2721 CONTINUE

!*          2.7.3  PWC

!     DO 2731 JCT = 1 , JPMXOCT
      NMKCMVSE(  6,  1,IOBTYP) = 1
      NMKCMVSE(  6,  2,IOBTYP) = 1
      NMKCMVSE(  6,  8,IOBTYP) = 1
      NMKCMVSE(  6,  9,IOBTYP) = 1
      NMKCMVSE(  6, 10,IOBTYP) = 1
      NMKCMVSE(  6, 11,IOBTYP) = 1
!2731 CONTINUE

!*          2.7.4  BRIGHTNESS TEMPERATURE

!     DO 2741 JCT = 1 , JPMXOCT
      NMKCMVSE( 50,  8,IOBTYP) = 1
      NMKCMVSE( 50,  9,IOBTYP) = 1
      NMKCMVSE( 50, 10,IOBTYP) = 1
      NMKCMVSE( 50, 11,IOBTYP) = 1
!2741 CONTINUE

!*          2.7.5  WIND FORCE

      NMKCMVSE( 49, 11,IOBTYP) = 1

!*          2.7.6  CLOUD LIQUIED WATER PATH

      NMKCMVSE( 60, 11,IOBTYP) = 1

!*          2.8    PAOB

      IOBTYP = 8

!*          2.8.1  GEOPOTENTIAL

      DO JCT = 1 , JPMXOCT
        NMKCMVSE(  3,JCT,IOBTYP) = 1
      ENDDO

!*          2.8.2  PRESSURE

      DO JCT = 1 , JPMXOCT
        NMKCMVSE(47,JCT,IOBTYP) = 1
      ENDDO

!*          2.9    SCATT.

      IOBTYP = 9

!*          2.9.1  RETRIEVED WINDS

      DO JCT = 1 , JPMXOCT
        NMKCMVSE(61,JCT,IOBTYP) = 1
        NMKCMVSE(62,JCT,IOBTYP) = 1
      ENDDO

!*          2.9.2  SIGMA 0

      DO JCT = 1 , JPMXOCT
        NMKCMVSE(53,JCT,IOBTYP) = 1
      ENDDO

!*          2.9.3  ESA WINDS

      DO JCT = 1 , JPMXOCT
        NMKCMVSE(48,JCT,IOBTYP) = 1
        NMKCMVSE(49,JCT,IOBTYP) = 1
      ENDDO

!*          2.10   RAW RADIANCE

      IOBTYP =10
!*
!-----------------------------------------------------------------------

!        3.        BUFR VARIABLE SELECTION
!                  -----------------------


!*          3.1    LAND SURFACE

      IOBTYP = 1

!*          3.1.1  10m WIND DIRECTION

      DO JCT = 1 , JPMXBST
        NBUFRVSE( 48,JCT,IOBTYP) = 1
      ENDDO

!*          3.1.2  10m WIND FORCE

      DO JCT = 1 , JPMXBST
        NBUFRVSE( 49,JCT,IOBTYP) = 1
      ENDDO

!*          3.1.3  2m TEMPERATURE

      DO JCT = 1 , JPMXBST
        NBUFRVSE( 10,JCT,IOBTYP) = 1
      ENDDO

!*          3.1.4  PRESSURE

      DO JCT = 1 , JPMXBST
        NBUFRVSE( 47,JCT,IOBTYP) = 1
      ENDDO

!*          3.1.5  PRESSURE TENDENCY

      DO JCT = 1 , JPMXBST
        NBUFRVSE( 13,JCT,IOBTYP) = 1
      ENDDO

!*          3.2.6  DEW POINT

      DO JCT = 1 , JPMXBST
        NBUFRVSE( 11,JCT,IOBTYP) = 1
      ENDDO

!*          3.2.7  SNOW

      DO JCT = 1 , JPMXBST
        NBUFRVSE( 25,JCT,IOBTYP) = 1
      ENDDO

!*          3.2.8  RAIN

      DO JCT = 1 , JPMXBST
        NBUFRVSE( 33,JCT,IOBTYP) = 1
        NBUFRVSE( 34,JCT,IOBTYP) = 1
      ENDDO

!*          3.2    SEA SURFACE

      IOBTYP = 2

!*          3.2.1  10m WIND DIRECTION

      DO JCT = 1 , JPMXBST
        NBUFRVSE( 48,JCT,IOBTYP) = 1
      ENDDO

!*          3.2.2  10m WIND FORCE

      DO JCT = 1 , JPMXBST
        NBUFRVSE( 49,JCT,IOBTYP) = 1
      ENDDO

!*          3.2.3  2m TEMPERATURE

      DO JCT = 1 , JPMXBST
        NBUFRVSE( 10,JCT,IOBTYP) = 1
      ENDDO

!*          3.2.4  PRESSURE

      DO JCT = 1 , JPMXBST
        NBUFRVSE( 47,JCT,IOBTYP) = 1
      ENDDO

!*          3.2.5  PRESSURE TENDENCY

      DO JCT = 1 , JPMXBST
        NBUFRVSE( 13,JCT,IOBTYP) = 1
      ENDDO

!*          3.2.6  SHIP SPEED/DIRECTION

      DO JCT = 1 , JPMXBST
        NBUFRVSE( 36,JCT,IOBTYP) = 1
        NBUFRVSE( 37,JCT,IOBTYP) = 1
      ENDDO

!*          3.2.7  DEW POINT

      DO JCT = 1 , JPMXBST
        NBUFRVSE( 11,JCT,IOBTYP) = 1
      ENDDO

!*          3.3    UPPER AIR SOUNDINGS

      IOBTYP = 3

!*          3.3.1  WIND DIRECTION

      DO JCT = 1 , JPMXBST
        NBUFRVSE( 48,JCT,IOBTYP) = 1
      ENDDO

!*          3.3.2  WIND SPEED

      DO JCT = 1 , JPMXBST
        NBUFRVSE( 49,JCT,IOBTYP) = 1
      ENDDO

!*          3.3.3  PRESSURE

      DO JCT = 1 , JPMXBST
        NBUFRVSE( 47,JCT,IOBTYP) = 1
      ENDDO

!*          3.3.4  HEIGHT

      DO JCT = 1 , JPMXBST
        NBUFRVSE(  3,JCT,IOBTYP) = 1
      ENDDO

!*          3.3.5  TEMPERATURE

      DO JCT = 1 , JPMXBST
        NBUFRVSE(  8,JCT,IOBTYP) = 1
      ENDDO

!*          3.3.6  DEW POINT

      DO JCT = 1 , JPMXBST
        NBUFRVSE(  9,JCT,IOBTYP) = 1
      ENDDO
      NBUFRVSE(  9,  8,IOBTYP) = 0

!*          3.4    SATELLITE SOUNDINGS

      IOBTYP = 4

!*          3.4.1  VIRTUAL TEMPERATURE

!     DO 3411 JCT = 1 , JPMXBST
      NBUFRVSE(  8,  1,IOBTYP) = 1
      NBUFRVSE(  8,  2,IOBTYP) = 1
      NBUFRVSE(  8,  3,IOBTYP) = 1
      NBUFRVSE(  8,  9,IOBTYP) = 1
      NBUFRVSE(  8, 11,IOBTYP) = 1
      NBUFRVSE(  8, 12,IOBTYP) = 1
      NBUFRVSE(  8, 13,IOBTYP) = 1
      NBUFRVSE(  8, 15,IOBTYP) = 1
      NBUFRVSE(  8, 16,IOBTYP) = 1
!3411 CONTINUE

!*          3.4.2  PWC

!     DO 3421 JCT = 1 , JPMXBST
      NBUFRVSE(  6,  1,IOBTYP) = 1
      NBUFRVSE(  6,  2,IOBTYP) = 1
      NBUFRVSE(  6,  3,IOBTYP) = 1
      NBUFRVSE(  6, 10,IOBTYP) = 1
      NBUFRVSE(  6, 12,IOBTYP) = 1
      NBUFRVSE(  6, 14,IOBTYP) = 1
      NBUFRVSE(  6, 16,IOBTYP) = 1
!3421 CONTINUE

!*          3.4.3  BRIGHTNESS TEMPERATURE

!     DO 3431 JCT = 1 , JPMXBST
      NBUFRVSE( 50,  1,IOBTYP) = 1
      NBUFRVSE( 50,  2,IOBTYP) = 1
      NBUFRVSE( 50,  3,IOBTYP) = 1
      NBUFRVSE( 50,  4,IOBTYP) = 1
      NBUFRVSE( 50,  5,IOBTYP) = 1
      NBUFRVSE( 50,  6,IOBTYP) = 1
!3431 CONTINUE

!*          3.5    AIREPS

      IOBTYP = 5

!*          3.5.1  WIND DIRECTION

      DO JCT = 1 , JPMXBST
        NBUFRVSE( 48,JCT,IOBTYP) = 1
      ENDDO

!*          3.5.2  WIND SPEED

      DO JCT = 1 , JPMXBST
        NBUFRVSE( 49,JCT,IOBTYP) = 1
      ENDDO

!*          3.5.3  TEMPERATURE

      DO JCT = 1 , JPMXBST
        NBUFRVSE(  8,JCT,IOBTYP) = 1
      ENDDO

!*          3.5.4  PRESSURE

      DO JCT = 1 , JPMXBST
        NBUFRVSE( 47,JCT,IOBTYP) = 1
      ENDDO

!*          3.6    SATOBS

      IOBTYP = 6

!*          3.6.1  WIND DIRECTION

      DO JCT = 1 , JPMXBST
        NBUFRVSE( 48,JCT,IOBTYP) = 1
      ENDDO
      NBUFRVSE( 48,  3,IOBTYP) = 0
      NBUFRVSE( 48,  4,IOBTYP) = 0

!*          3.6.2  WIND SPEED

      DO JCT = 1 , JPMXBST
        NBUFRVSE( 49,JCT,IOBTYP) = 1
      ENDDO
      NBUFRVSE( 49,  3,IOBTYP) = 0
      NBUFRVSE( 49,  4,IOBTYP) = 0

!*          3.6.3  TEMPERATURE

      DO JCT = 1 , JPMXBST
        NBUFRVSE(  8,JCT,IOBTYP) = 0
      ENDDO

!*          3.6.4  PRESSURE

      DO JCT = 1 , JPMXBST
        NBUFRVSE( 47,JCT,IOBTYP) = 1
      ENDDO

!*          3.7    ERS-1/SSMI

      IOBTYP = 7

!*          3.7.1  SIGMA 0

      DO JCT = 1 , JPMXBST
        NBUFRVSE( 53,JCT,IOBTYP) = 1
      ENDDO

!*          3.7.2  ESA WINDS

      DO JCT = 1 , JPMXBST
        NBUFRVSE( 48,JCT,IOBTYP) = 1
        NBUFRVSE( 49,JCT,IOBTYP) = 1
      ENDDO

!*          3.7.3  SSMI

      DO JCT = 1 , JPMXBST
        NBUFRVSE( 50,JCT,IOBTYP) = 1
      ENDDO

!*          3.8    PAOB

      IOBTYP = 8

!*          3.8.1  PRESSURE

      DO JCT = 1 , JPMXBST
        NBUFRVSE( 47,JCT,IOBTYP) = 1
      ENDDO
!*
!-----------------------------------------------------------------------

!        4.        OVERRIDE DEFAULT VALUES
!                  -----------------------


!*          4.1    OVERRIDE GLOBAL PARAMETERS VALUES

      CALL READNL('NAMGLP')

!*          4.2    OVERRIDE MAKE CMA VALUES

      CALL READNL('NAMMKCMA')

!*          4.3    OVERRIDE DIAGNOSTICS VALUES

      CALL READNL('NAMDIA')

!*          4.4    OVERRIDE BUFR VALUES

      CALL READNL('NAMBUFR')

!*          4.5    OVERRIDE CMA VALUES

      CALL READNL('NAMCMA')

!*          4.6    OVERRIDE SIM. OBS. VALUES

      CALL READNL('NAMSIM')

!*          4.7    OVERRIDE OLD CMA VALUES

      CALL READNL('NAMOCMA')
!*
!-----------------------------------------------------------------------

!        5.        ADJSUT AND CROSS CHECK VALUES
!                  -----------------------------


!*          5.0    DATE AND TIME

      IF(NANDAT.EQ.999999.OR.
     &   NANTIM.EQ.999999    )     THEN
        WRITE(NOUT,9901)
        WRITE(NOUT,'('' INVALID ANALYSIS DATE/TIME'')')
        WRITE(NOUT,'('' NANDAT = '',I10)') NANDAT
        WRITE(NOUT,'('' NANTIM = '',I10)') NANTIM
      ENDIF

!*          5.0.2  CENTURY DAY

      IRET   = 0
      NANCDY = IYMD2CD(NANDAT,IRET)
      IF(IRET.NE.0)     THEN
        WRITE(NOUT,'(''0DEFMKCMA ERROR: '',I10,
     &               '' IN IYMD2CD'')') IRET
        CALL ENDRUN
      ENDIF

!*          5.0.3  ANALYSIS HOUR AND MINUTE

      NANHOU = NANTIM / 10000
      NANMIN = NANHOU * 60

!*          5.1    ADDJUST VALUES OF LATS AND LONS

      ZEPSMAC=1.E-10
      OBNLAT = OBNLAT + ZEPSMAC
      OBSLAT = OBSLAT - ZEPSMAC
      OBWLON = OBWLON - ZEPSMAC
      OBELON = OBELON + ZEPSMAC
      EXNLAT = EXNLAT + ZEPSMAC
      EXSLAT = EXSLAT - ZEPSMAC
      EXWLON = EXWLON - ZEPSMAC
      EXELON = EXELON + ZEPSMAC
      IF(LOPRBUFR.OR.LOPRCMA)             THEN
        RDINLAT = RDINLAT + ZEPSMAC
        RDISLAT = RDISLAT - ZEPSMAC
        RDIWLON = RDIWLON - ZEPSMAC
        RDIELON = RDIELON + ZEPSMAC
      ENDIF

!*          5.2    CHECK FOR VALID OBSERVATION EXTRACTION AREA BOUNDARY

      IF(OBNLAT.GT.  90.01 .OR. OBNLAT.LT. -90.01 .OR.
     &   OBSLAT.GT.  90.01 .OR. OBSLAT.LT. -90.01 .OR.
     &   OBWLON.LT.-180.01 .OR. OBWLON.GT. 180.01 .OR.
     &   OBELON.LT.-180.01 .OR. OBELON.GT. 180.01     ) THEN
        WRITE(NOUT,9901)
        WRITE(NOUT,'('' INVALID OBSERVATION AREA BOUNDARY'')')
        WRITE(NOUT,'('' OBNLAT = '',F20.6)') OBNLAT
        WRITE(NOUT,'('' OBSLAT = '',F20.6)') OBSLAT
        WRITE(NOUT,'('' OBWLON = '',F20.6)') OBWLON
        WRITE(NOUT,'('' OBELON = '',F20.6)') OBELON
        CALL ENDRUN
      ENDIF

!*          5.3    CHECK FOR EMPTY OBSERVATION EXTRACTION AREA

      IF(OBNLAT.LE.OBSLAT .OR. OBWLON.EQ.OBELON) THEN
        WRITE(NOUT,9902)
        WRITE(NOUT,'('' OBSERVATION AREA EMPTY'',/,
     &   '' NO OBSERVATIONS WILL BE USED'',
     &   '' IN THE ANALYSIS'')')
        WRITE(NOUT,'('' OBNLAT = '',F20.6)') OBNLAT
        WRITE(NOUT,'('' OBSLAT = '',F20.6)') OBSLAT
        WRITE(NOUT,'('' OBWLON = '',F20.6)') OBWLON
        WRITE(NOUT,'('' OBELON = '',F20.6)') OBELON
        WRITE(NOUT,9902)
      ENDIF

!*          5.4    CHECK FOR VALID EXCLUSION OBSERVATION AREA BOUNDARY


!*          5.4.1  CHECK FOR OBS./CODE TYPE SWITCHES

      IF(.NOT.LSYNOP .OR..NOT.LAIREP .OR..NOT.LSATOB .OR.
     &   .NOT.LODRIBU.OR..NOT.LTEMP  .OR..NOT.LOPILOT.OR.
     &   .NOT.LSATEM .OR..NOT.LOPAOB .OR..NOT.LSCATT .OR.
     &   .NOT.LRARAD                                 .OR.
     &   .NOT.LCD011 .OR..NOT.LCD014 .OR..NOT.LCD021 .OR.
     &   .NOT.LCD022 .OR..NOT.LCD023 .OR..NOT.LCD024 .OR.
     &   .NOT.LCD041 .OR..NOT.LCD141 .OR..NOT.LCD241 .OR.
     &   .NOT.LCD144 .OR..NOT.LCD145                 .OR.
     &   .NOT.LCD088 .OR..NOT.LCD089 .OR..NOT.LCD090 .OR.
     &   .NOT.LCD188 .OR..NOT.LCD063                 .OR.
     &   .NOT.LCD064 .OR..NOT.LCD165 .OR..NOT.LCD035 .OR.
     &   .NOT.LCD036 .OR..NOT.LCD135 .OR..NOT.LCD039 .OR.
     &   .NOT.LCD037                                 .OR.
     &   .NOT.LCD040 .OR..NOT.LCD032 .OR..NOT.LCD033 .OR.
     &   .NOT.LCD086 .OR..NOT.LCD186 .OR..NOT.LCD200 .OR.
     &   .NOT.LCD201 .OR..NOT.LCD202 .OR..NOT.LCD210 .OR.
     &   .NOT.LCD211 .OR..NOT.LCD212                     ) THEN

!*          5.4.2  CHECK FOR EXCLUSION ARERA

        IF(EXNLAT.GT.  90.01 .OR. EXNLAT.LT. -90.01.OR.
     &   EXSLAT.GT.  90.01. OR. EXSLAT.LT. -90.01.OR.
     &   EXWLON.GT. 180.01. OR. EXWLON.LT.-180.01.OR.
     &   EXELON.GT. 180.01. OR. EXELON.LT.-180.01    )     THEN
          WRITE(NOUT,9901)
          WRITE(NOUT,'(''0INVALID EXCLUSION AREA BOUNDARY'')')
          WRITE(NOUT,'('' EXNLAT = '',F20.6)') EXNLAT
          WRITE(NOUT,'('' EXSLAT = '',F20.6)') EXSLAT
          WRITE(NOUT,'('' EXWLON = '',F20.6)') EXWLON
          WRITE(NOUT,'('' EXELON = '',F20.6)') EXELON
          CALL ENDRUN
        ENDIF
      ENDIF

!*          5.5    CHECK FOR VALID DIAGNOSTICS OBSERVATION AREA

      IF(LOPRBUFR.OR.LOPRCMA) THEN
        IF(RDINLAT.GT.  90.01 .OR. RDINLAT.LT.-90.01 .OR.
     &   RDISLAT.GT.  90.01 .OR. RDISLAT.LT.-90.01 .OR.
     &   RDIWLON.LT.-180.01 .OR. RDIWLON.GT.180.01 .OR.
     &   RDIELON.LT.-180.01 .OR. RDIELON.GT.180.01 .OR.
     &   RDINLAT.LE.RDISLAT .OR. RDIWLON.EQ.RDIELON    ) THEN
          WRITE(NOUT,'(''0INVALID DIAGNOSTIC PRINT AREA'')')
          WRITE(NOUT,'('' RDINLAT = '',F20.6)') RDINLAT
          WRITE(NOUT,'('' RDISLAT = '',F20.6)') RDISLAT
          WRITE(NOUT,'('' RDIWLON = '',F20.6)') RDIWLON
          WRITE(NOUT,'('' RDIELON = '',F20.6)') RDIELON
          WRITE(NOUT,'('' DIAGNOSTIC PRINT SWITCHED OFF'')')
          LOPRBUFR=.FALSE.
          LOPRCMA =.FALSE.
        ENDIF
      ENDIF

!*          5.6    CHECK FOR VALID NO. OF DEPATURES

      IF(NODEPT.GT.NMXDEP)  THEN
        WRITE(NOUT,'(''0INVALID NO. OF DEPARTURE WORDS'')')
        WRITE(NOUT,'('' NO. OF ASKED WORDS: '',I5)') NODEPT
        WRITE(NOUT,'('' MAX. NO. OF WORDS : '',I5)') NMXDEP
        CALL ENDRUN
      ENDIF

!*          5.7    CHECK FOR VALID NO. OF UPDATES 

      IF(NRESUPD.GT.NMXUPD)  THEN
        WRITE(NOUT,'(''0INVALID NO. OF UPDATES'')')
        WRITE(NOUT,'('' NO. OF ASKED UPDATES: '',I5)') NRESUPD
        WRITE(NOUT,'('' MAX. NO. OF UPDATES : '',I5)') NMXUPD
        CALL ENDRUN
      ENDIF

!*          5.8    CHECK FOR VALID TIME SLOTS/NO. OF FILES

      IF(NO6HTSL.GT.NMX6HTSL) THEN
        WRITE(NOUT,'(''0INVALID NO. OF 6HR TIME SLOTS'')')
        WRITE(NOUT,'('' NO. OF ASKED 6H TIME SLOTS:'',I5)') NO6HTSL
        WRITE(NOUT,'('' MAX. NO. OF 6H TIME SLOTS :'',I5)') NMX6HTSL
        CALL ENDRUN
      ENDIF

      IF(NOBFPTS.GT.NMXBFPTS) THEN
        WRITE(NOUT,'(''0INVALID NO. OF BUFR FILES PER TIME SLOT'')')
        WRITE(NOUT,'('' NO. OF ASKED BUFR FILES:'',I5)') NOBFPTS
        WRITE(NOUT,'('' MAX. NO. OF BUFR FILES :'',I5)') NMXBFPTS
        CALL ENDRUN
      ENDIF

      IF(NOSFPTS.GT.NMXSFPTS) THEN
        WRITE(NOUT,'(''0INVALID NO. OF SIM. OBS. FILES PER TIME'',
     &   '' SLOT'')')
        WRITE(NOUT,'('' NO. OF ASKED SIM. OBS. FILES:'',I5)') NOSFPTS
        WRITE(NOUT,'('' MAX. NO. OF SIM. OBS. FILES :'',I5)') NMXSFPTS
        CALL ENDRUN
      ENDIF

      IF(NOCFPTS.GT.NMXCFPTS) THEN
        WRITE(NOUT,'(''0INVALID NO. OF OLD CMA FILES PER TIME'',
     &   '' SLOT'')')
        WRITE(NOUT,'('' NO. OF ASKED SIM. OBS. FILES:'',I5)') NOCFPTS
        WRITE(NOUT,'('' MAX. NO. OF SIM. OBS. FILES :'',I5)') NMXCFPTS
        CALL ENDRUN
      ENDIF

      IF(NOTSL  .GT.NMXTSL  ) THEN
        WRITE(NOUT,'(''0INVALID NO. OF OUTPUT TIME SLOTS'')')
        WRITE(NOUT,'('' NO. OF ASKED TIME SLOTS:'',I5)') NOTSL
        WRITE(NOUT,'('' MAX. NO. OF TIME SLOTS :'',I5)') NMXTSL
        CALL ENDRUN
      ENDIF

      IF(NOCMA  .GT.NMXCMA  ) THEN
        WRITE(NOUT,'(''0INVALID NO. OF OUTPUT CMA FILES'')')
        WRITE(NOUT,'('' NO. OF ASKED CMA FILES:'',I5)') NOCMA
        WRITE(NOUT,'('' MAX. NO. OF CMA FILES :'',I5)') NMXCMA
        CALL ENDRUN
      ENDIF

      IF(NOBF   .GT.NMXBF   ) THEN
        WRITE(NOUT,'(''0INVALID NO. OF OUTPUT BUFR FILES'')')
        WRITE(NOUT,'('' NO. OF ASKED BUFR FILES:'',I5)') NOBF
        WRITE(NOUT,'('' MAX. NO. OF BUFR FILES :'',I5)') NMXBF
        CALL ENDRUN
      ENDIF

      IF(LIFSCOMM)     THEN
        IF(.NOT.L3DVAR)   THEN
          WRITE(NOUT,'(''0IFS COMMUNICATION FILE CAN NOT'',
     &     '' BE CREATED FOR SINGLE TASK 4D JOB'')')
          WRITE(NOUT,'('' HENCE, SWICHED OFF'')')
          LIFSCOMM = .FALSE.
        ENDIF
      ENDIF

!*          5.9    CHECK FOR VALID PRESENCE OF OPTIONAL HEADERS FOR
!                  TOVS/SSMI/TRMM/LEVEL-1C DATA

      LLMPROF = LMODPRF.AND.LMPSATEM

!*          5.9.1  TOVS

      IF(LTOVSOH)           THEN
        IF(.NOT.LTOPASS.AND.
     &   .NOT.LTO1DVA.AND.
     &   .NOT.LTO1DSL.AND.
     &   .NOT.LTO1DUL.AND.
     &   .NOT.LTOBICO.AND.
     &   .NOT.LLMPROF     ) THEN
          WRITE(NOUT,'(''0INVALID REQUEST'')')
          WRITE(NOUT,'('' TOVS EXTENDED OPTIONAL HEADER ASKED FOR'',
     &     '' WITHOUT THE CONTENT'')')
          CALL ENDRUN
        ENDIF
      ELSE
        IF(LTOPASS.OR.
     &   LTO1DVA.OR.
     &   LTO1DSL.OR.
     &   LTO1DUL.OR.
     &   LTOBICO.OR.
     &   LLMPROF    )       THEN
          WRITE(NOUT,'(''0INVALID REQUEST'')')
          WRITE(NOUT,'('' TOVS EXTENDED OPTIONAL HEADER NOT ASKED'',
     &     '' FOR, BUT THE CONTENT IS'')')
          CALL ENDRUN
        ENDIF
      ENDIF

!*          5.9.2  SSMI/TRMM

      IF(LSSMIOH)           THEN
        IF(.NOT.LSSPASS.AND.
     &   .NOT.LSS1DVA.AND.
     &   .NOT.LSS1DSL.AND.
     &   .NOT.LSS1DUL.AND.
     &   .NOT.LLMPROF     ) THEN
          WRITE(NOUT,'(''0INVALID REQUEST'')')
          WRITE(NOUT,'('' SSMI/TRMM EXTENDED OPTIONAL HEADER'',
     &     '' ASKED FOR WITHOUT THE CONTENT'')')
          CALL ENDRUN
        ENDIF
      ELSE
        IF(LSSPASS.OR.
     &   LSS1DVA.OR.
     &   LSS1DSL.OR.
     &   LSS1DUL.OR.
     &   LLMPROF    )       THEN
          WRITE(NOUT,'(''0INVALID REQUEST'')')
          WRITE(NOUT,'('' SSMI/TRMM EXTENDED OPTIONAL HEADER'',
     &     '' NOT ASKED FOR, BUT THE CONTENT IS'')')
          CALL ENDRUN
        ENDIF
      ENDIF

!*          5.9.3  LEVEL-1C RADIANCE DATA

      IF(LATOVOH)           THEN
        IF(.NOT.LATPASS.AND.
     &   .NOT.LAT1DVA.AND.
     &   .NOT.LAT1DSL.AND.
     &   .NOT.LAT1DUL.AND.
     &   .NOT.LATBICO.AND.
     &   .NOT.LLMPROF     ) THEN
          WRITE(NOUT,'(''0INVALID REQUEST'')')
          WRITE(NOUT,'('' LEVEL-1C RADIANCES 
     & EXTENDED OPTIONAL HEADER ASKED FOR'',
     &     '' WITHOUT THE CONTENT'')')
          CALL ENDRUN
        ENDIF
      ELSE
        IF(LATPASS.OR.
     &   LAT1DVA.OR.
     &   LAT1DSL.OR.
     &   LAT1DUL.OR.
     &   LATBICO.OR.
     &   LLMPROF    )       THEN
          WRITE(NOUT,'(''0INVALID REQUEST'')')
          WRITE(NOUT,'(''LEVEL-1C RADIANCE 
     & EXTENDED OPTIONAL HEADER NOT ASKED'',
     &     '' FOR, BUT THE CONTENT IS'')')
          CALL ENDRUN
        ENDIF
      ENDIF
!*
!-----------------------------------------------------------------------

!        6.       RETURN
!                 ------

      RETURN

 9901 FORMAT('0ERROR IN SUBROUTINE DEFMKCMA')
 9902 FORMAT(///,'***   ***   ***   ***   ***   ***   ***   ***',///)

      END SUBROUTINE DEFMKCMA
