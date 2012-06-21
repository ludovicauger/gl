      SUBROUTINE DEFRUN(CDRUN)

!**** SUBROUTINE DEFRUN - DEFINE CONTROL PARAMETERS A GIVEN RUN

!        D. VASILJEVIC  ECMWF     22/2/94

!     PURPOSE
!     -------

!        DEFINE RUN CONTROL PARAMETERS

!**   INTERFACE
!     ---------

!        CALL DEFRUN(CDRUN)
!     WHERE:
!           CDRUN  = RUN NAME

!        DEFRUN IS CALLED FROM

!     METHOD
!     ------

!        DEPENDING ON RUN TYPE AN APPROPRIATE ROUTINE IS CALLED.

!     EXTERNALS
!     ---------

!        DEFMKCMA - DEFINE MAKE CMA RUN
!        DEFTOOLS - DEFINE TOOLS RUN
!        DEFBFDBA - DEFINE BUFR FEEDBACK RUN
!        DEFCFDBA - DEFINE OLD CMA FEEDBACK RUN
!        ENDRUN   - ERROR EXIT ROUTINE

!-----------------------------------------------------------------------


      USE PARCMA   , ONLY : JPMXOTP  ,JPMXOCT  ,JPMXVAR
      USE YOMCMA   , ONLY : NDEPLISL ,NDEPLIST ,NODEPT   ,NRESUPD  ,
     &            NUSDUPD  ,NOSIMUL  ,NO1DVLV  ,NO1DVVA  ,NO1DVSLV ,
     &            NO1DVLVA ,NO1DVVAA ,NO1DVSLVA,NO1DVLVS ,NO1DVVAS ,
     &            NO1DSLVS ,NOMODLV  ,NOMODUV  ,NOMODSV  ,LICMAMER ,
     &            LOCMAMER ,LMODPRF  ,LMPSYNOP ,LMPAIREP ,LMPSATOB ,
     &            LMPDRIBU ,LMPTEMP  ,LMPPILOT ,LMPSATEM ,LMPPAOB  ,
     &            LMPSCAT  ,LMPRRAWR ,LTOVSOH  ,LTOPASS  ,LTO1DVA  ,
     &            LTO1DSL  ,LTO1DUL  ,LTOBICO  ,LSSMIOH  ,LSSPASS  ,
     &            LSS1DVA  ,LSS1DSL  ,LSS1DUL  ,LATOVOH  ,LATPASS  ,
     &            LAT1DVA  ,LAT1DSL  ,LAT1DUL  ,LATBICO
      USE YOMOCMA  , ONLY : LOCMAF   ,LIOCMMER ,LOOCMMER ,LOCM2NCM ,
     &            LNCM2OCM
      USE PARBUFR  , ONLY : JPMXBOT  ,JPMXBST
      USE COMBUFR  , ONLY : NBFDATE  ,NBFTIME  ,LCONVF   ,LTOVSF   ,
     &            LATOVF   ,LSCATF   ,LSSMIF   ,LGEOSF   ,LAUXBF   ,
     &            LFDBBF   ,LTEMBF   ,LBUFRFC  ,LBIGVALU ,LSPEEDUP ,
     &            LBOPRPRO ,LIBUFMER ,LOBUFMER ,LBSSPLIT ,LBSCOMPR ,
     &            LHATBUEN ,LBFCFAIL ,LBIGVALUE
      USE YOMSIM   , ONLY : LSIMULF  ,LISIMMER
      USE COMRUN   , ONLY : NPPROCV1 ,NPPROCV2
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
     &            LBERST02 ,LBERST03 ,LBOTPAOB ,LBPAST01 ,NANDAT   ,
     &            LBUSSTTR ,LBUSSTRS ,
     &            NANTIM   ,NTBMAR   ,NTFMAR   ,N4DMIN   ,NMX6HTSL ,
     &            NO6HTSL  ,NOBFPTS  ,NOSFPTS  ,NOCFPTS  ,NOTSL    ,
     &            NOCMA    ,NOBF     ,NTIMSL   ,NCENDA   ,NCENHO   ,
     &            OBNLAT   ,OBSLAT   ,OBWLON   ,OBELON   ,EXNLAT   ,
     &            EXSLAT   ,EXWLON   ,EXELON
      USE YOMMKCMA , ONLY : LNOEDGES ,LSURPR   ,LZTCONS  ,LSPEHUM  ,
     &            LQERRFRH ,LQERRFT  ,LQERRFP  ,LTENDCOR ,LERRPERS ,
     &            LIFDBACK ,LIFSCOMM ,LSCATINT ,LSINOSOL ,LSCATTHI ,
     &            LTOTSCTH ,NMKCMVSE ,NBUFRVSE ,NTHINSCA ,
     &            LBIASCV  ,LTBIASC  ,LHBIASC  ,LBIASCVO
      USE YOMFDBAC , ONLY : LFDBKPR  ,LFBREVST ,LFBREVE1 ,LFBRBLEV ,
     &            LFBREVE2 ,LFBRSTAT ,LFBDFLAG ,LFBDFGFL ,LFBDANFL ,
     &            LFBDBLFL ,LFBDDEFL ,LFBDFIFL ,LFBDEVST ,LFBDEVE1 ,
     &            LFBDBLEV ,LFBDEVE2 ,LFBDSTAT ,LFBDQCCO ,LNEWQCCO ,
     &            LFBDDEPT ,LFBDFGDE ,LFBDANDE ,LFBDUIDE ,LFBDUHDE ,
     &            LFBDULID ,LFBDULFD ,LFBDSIDE ,LFBDFIDE ,LEMULDEP ,
     &            LFEEDTPR ,LFEEDTP  ,LTHPWTOG ,LFEEDRA  ,
     &            LPRESAFB ,LNEWSTTPD,LPRESABI ,LPRESASD ,LPRESAFG ,
     &                      LTO1DVF  ,LTO1DSF  ,LTO1DUF  ,LTOBICF  ,
     &            LPREASFB ,LPREASBI ,LPREASSD ,LPREASFG ,
     &                      LAT1DVF  ,LAT1DSF  ,LAT1DUF  ,LATBICF  ,
     &            LSTO1DVT ,
     &            LPRESSFB ,LNEWSTSPD,LPRESSFD ,LPRESSBI ,LSS1DUF  ,
     &                      LSS1DSF  ,LSS1DVCF ,LSS1DVF  ,
     &            LPRESCFB ,LSINGFBF ,
     &            LNEWSFES ,LNEWFLST ,LNBUFRTB ,LBITSHIF ,LBUFRCOM ,
     &            LFDBKMUP ,LFDBKOCC ,
     &            LFDBKDTC ,LFDBKPOC ,LFDBKSIC ,LFBDERRS ,LFBDFIER ,
     &            LFBDOBER ,LFBDPEER ,LFBDREER ,LFBDFGER ,
     &            LAIREPSQ ,LSATOBSQ
      USE COMTOOLS , ONLY : LBUFTOOL ,LSPLITR  ,LBUGDE   ,LBUGEN   ,
     &            LBUGKY   ,LBUGRE   ,LCMATOOL ,LCMAFD   ,LSIMTOOL ,
     &            LSIMCONV
      USE PARDIA   , ONLY : JPMXSRLL
      USE COMDIA   , ONLY : LOPRCMA  ,LOPRCMD  ,LOPRBUFR ,LDATCO   ,
     &            LCONVER  ,LCONTEP  ,LFBDVOUT ,LUV2W    ,LANYPR   ,
     &            LRMS     ,RDINLAT  ,RDISLAT  ,RDIWLON  ,RDIELON  ,
     &            NOCTRQ   ,NOBNUM   ,NBURAN1  ,NBURAN2  ,NSKIPBR  ,
     &            LODEBEN  ,LODEBENP
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
      CHARACTER*(*)
     & CDRUN
!*
!-----------------------------------------------------------------------

!        1.        RUN DEFINITIONS PRESET
!                  ----------------------


!*          1.1    COMMON COMRUN

      CLPPROV1 = 'P.VN'
      CLPPROV2 = '.001'
      READ(CLPPROV1(1:4),'(A4)') NPPROCV1
      READ(CLPPROV2(1:4),'(A4)') NPPROCV2

!*          1.2    COMMON YOMGLP

      L3DVAR   = .TRUE.
      L3DFGAT  = .FALSE.
      LINCREM  = .TRUE.
      LCANARI  = .FALSE.

      NANDAT   =  999999
      NANTIM   =  999999

      NCENDA   =  0
      NCENHO   =  4
      NTIMSL   =  7

      NTBMAR   =  0
      NTFMAR   =  0
      N4DMIN   =  0

      NO6HTSL  =  1
      NOBFPTS  =  7
      NOSFPTS  =  1
      NOCFPTS  =  1
      NOTSL    =  1
      NOCMA    =  1  
      NOBF     =  1

      LSYNOP   = .FALSE.
      LCD011   = .FALSE.
      LCD014   = .FALSE.
      LCD021   = .FALSE.
      LCD022   = .FALSE.
      LCD023   = .FALSE.
      LCD024   = .FALSE.

      LAIREP   = .FALSE.
      LCD041   = .FALSE.
      LCD141   = .FALSE.
      LCD142   = .FALSE.
      LCD144   = .FALSE.
      LCD145   = .FALSE.
      LCD241   = .FALSE.

      LSATOB   = .FALSE.
      LCD088   = .FALSE.
      LCD089   = .FALSE.
      LCD090   = .FALSE.
      LCD188   = .FALSE.

      LODRIBU  = .FALSE.
      LCD063   = .FALSE.
      LCD064   = .FALSE.
      LCD165   = .FALSE.
      LCD160   = .FALSE.

      LTEMP    = .FALSE.
      LCD035   = .FALSE.
      LCD036   = .FALSE.
      LCD037   = .FALSE.
      LCD135   = .FALSE.
      LCD039   = .FALSE.
      LCD040   = .FALSE.
      LCD137   = .FALSE.

      LOPILOT  = .FALSE.
      LCD032   = .FALSE.
      LCD033   = .FALSE.
      LCD034   = .FALSE.

      LSATEM   = .FALSE.
      LCD086   = .FALSE.
      LCD186   = .FALSE.
      LCD185   = .FALSE.
      LCD184   = .FALSE.
      LCD200   = .FALSE.
      LCD201   = .FALSE.
      LCD202   = .FALSE.
      LCD210   = .FALSE.
      LCD211   = .FALSE.
      LCD212   = .FALSE.
      LCD215   = .FALSE.

      LOPAOB   = .FALSE.
      LCD180   = .FALSE.

      LSCATT   = .FALSE.
      LCD008   = .FALSE.
      LCD122   = .FALSE.
      LCD210SC = .FALSE.

      LRARAD   = .FALSE.
      LCD001   = .FALSE.

      OBNLAT   =      90.
      OBSLAT   =     -90.
      OBWLON   =    -180.
      OBELON   =     180.

      EXNLAT   =      90.
      EXSLAT   =     -90.
      EXWLON   =    -180.
      EXELON   =     180.

!*          1.3    COMMONS YOMCMA/YOMMKCMA

      LNOEDGES = .FALSE.

      LSURPR   = .FALSE.
      LZTCONS  = .FALSE.
      LSPEHUM  = .FALSE.
      LQERRFRH = .FALSE.
      LQERRFT  = .FALSE.
      LQERRFP  = .FALSE.
      LTENDCOR = .FALSE.
      LERRPERS = .FALSE.
      LBIASCV  = .FALSE.
      LTBIASC  = .FALSE.
      LHBIASC  = .FALSE.
      LBIASCVO = .FALSE.

      LIFDBACK = .FALSE.

      LIFSCOMM = .FALSE.

      LSCATINT = .FALSE.
      LSINOSOL = .FALSE.
      LSCATTHI = .FALSE.
      LTOTSCTH = .FALSE.
      NTHINSCA = 4

      LICMAMER = .FALSE.
      LOCMAMER = .FALSE.

      NODEPT   =       0
      NRESUPD  =       0
      NUSDUPD  =       0
      NOSIMUL  =       0

      NO1DVLV  =      40
      NO1DVVA  =       5
      NO1DVSLV =      16

      NO1DVLVA =      40
      NO1DVVAA =       5
      NO1DVSLVA=      16

      NO1DVLVS =      40
      NO1DVVAS =       7
      NO1DSLVS =      15

      LMODPRF  = .FALSE.
      NOMODLV  =      31
      NOMODUV  =       4
      NOMODSV  =      15
      LMPSYNOP = .FALSE.
      LMPAIREP = .FALSE.
      LMPSATOB = .FALSE.
      LMPDRIBU = .FALSE.
      LMPTEMP  = .FALSE.
      LMPPILOT = .FALSE.
      LMPSATEM = .FALSE.
      LMPPAOB  = .FALSE.
      LMPSCAT  = .FALSE.
      LMPRRAWR = .FALSE.

      LTOVSOH  = .TRUE.
      LTOPASS  = .TRUE.
      LTO1DVA  = .TRUE.
      LTO1DSL  = .TRUE.
      LTO1DUL  = .TRUE.
      LTOBICO  = .TRUE.
      LSSMIOH  = .TRUE.
      LSSPASS  = .TRUE.
      LSS1DVA  = .TRUE.
      LSS1DSL  = .TRUE.
      LSS1DUL  = .TRUE.
      LATOVOH  = .TRUE.
      LATPASS  = .TRUE.
      LAT1DVA  = .TRUE.
      LAT1DSL  = .TRUE.
      LAT1DUL  = .TRUE.
      LATBICO  = .TRUE.

      DO J1 = 1,JPMXOTP
        DO J2 = 1,JPMXOCT
          DO J3 = 1,JPMXVAR
            NMKCMVSE(J3,J2,J1) = 0
          ENDDO
        ENDDO
      ENDDO

      DO J1 = 1,JPMXBOT
        DO J2 = 1,JPMXBST
          DO J3 = 1,JPMXVAR
            NBUFRVSE(J3,J2,J1) = 0
          ENDDO
        ENDDO
      ENDDO

      NDEPLISL =     319
      DO JDEPL = 0,NDEPLISL
        NDEPLIST(JDEPL) = 0
      ENDDO

!*          1.4    COMMON COMTOOLS

      LCMATOOL = .FALSE.
      LCMAFD   = .FALSE.
      LBUFTOOL = .FALSE.
      LSPLITR  = .FALSE.
      LBUGDE   = .FALSE.
      LBUGEN   = .FALSE.
      LBUGKY   = .FALSE.
      LBUGRE   = .FALSE.
      LSIMTOOL = .FALSE.
      LSIMCONV = .FALSE.

!*          1.5    COMMON COMDIA

      LOPRBUFR = .FALSE.
      LOPRCMA  = .FALSE.
      LOPRCMD  = .FALSE.
      RDINLAT  =     999.
      RDISLAT  =     999.
      RDIWLON  =     999.
      RDIELON  =     999.
      LDATCO   = .FALSE.
      LCONVER  = .FALSE.
      LCONTEP  = .FALSE.
      LODEBEN  = .FALSE.
      LODEBENP = .FALSE.
      LRMS     = .FALSE.
      NOCTRQ   =     999
      NOBNUM   =       0
      NBURAN1  =       0
      NBURAN2  =       0
      LFBDVOUT = .FALSE.
      LANYPR   = .FALSE.
      LUV2W    = .FALSE.
      DO JSET = 1 , JPMXSRLL
        NSKIPBR(JSET) = 0
      ENDDO

!*          1.6    COMMON COMBUFR

      DO JBF = 1 , NMX6HTSL
        LCONVF (JBF)  = .FALSE.
        LTOVSF (JBF)  = .FALSE.
        LATOVF (JBF)  = .FALSE.
        LSCATF (JBF)  = .FALSE.
        LSSMIF(JBF)   = .FALSE.
        LGEOSF(JBF)   = .FALSE.
        LAUXBF (JBF)  = .FALSE.
        NBFDATE(JBF)  = 0
        NBFTIME(JBF)  = 0
      ENDDO
      LTEMBF   = .FALSE.
      LFDBBF   = .FALSE.

      LBOTLSUR = .FALSE.
      LBLSSTSY = .FALSE.
      LBLSSTH1 = .FALSE.
      LBLSSTSA = .FALSE.
      LBLSSTH2 = .FALSE.
      LBLSSTAS = .FALSE.
      LBLSSTH3 = .FALSE.

      LBOTSSUR = .FALSE.
      LBSSSTD1 = .FALSE.
      LBSSSTAS = .FALSE.
      LBSSSTRS = .FALSE.
      LBSSSTS1 = .FALSE.
      LBSSSTS2 = .FALSE.
      LBSSSTD2 = .FALSE.
      LBSSSTD3 = .FALSE.

      LBOTUPAS = .FALSE.
      LBUSSTPI = .FALSE.
      LBUSSTPS = .FALSE.
      LBUSSTWP = .FALSE.
      LBUSSTTS = .FALSE.
      LBUSSTTD = .FALSE.
      LBUSSTTM = .FALSE.
      LBUSSTTE = .FALSE.
      LBUSSTTR = .FALSE.
      LBUSSTRS = .FALSE.

      LBOTSATS = .FALSE.
      LBSSTHT1 = .FALSE.
      LBSSTHT2 = .FALSE.
      LBSSTHT3 = .FALSE.
      LBSSTHT4 = .FALSE.
      LBSSTHT5 = .FALSE.
      LBSSSTTR = .FALSE.
      LBSSSTTI = .FALSE.
      LBSSTPAO = .FALSE.
      LBSSTSLT = .FALSE.
      LBSSTSPW = .FALSE.
      LBSSTSHT = .FALSE.
      LBSSTSME = .FALSE.
      LBSSTTLT = .FALSE.
      LBSSTTPW = .FALSE.
      LBSSTTHT = .FALSE.
      LBSSTTME = .FALSE.

      LBOTAIRE = .FALSE.
      LBAISTAI = .FALSE.
      LBAISTCO = .FALSE.
      LBAISTAM = .FALSE.
      LBAISTAC = .FALSE.

      LBOTSATO = .FALSE.
      LBSOSTTW = .FALSE.
      LBSOSTWO = .FALSE.
      LBSOSTT1 = .FALSE.
      LBSOSTT2 = .FALSE.
      LBSOST86 = .FALSE.
      LBSOST87 = .FALSE.

      LBOTERS1 = .FALSE.
      LBERST01 = .FALSE.
      LBERST02 = .FALSE.
      LBERST03 = .FALSE.

      LBOTPAOB = .FALSE.
      LBPAST01 = .FALSE.

      LBUFRFC  = .FALSE.
      LBFCFAIL = .FALSE.
      LBIGVALU = .FALSE.
      LBIGVALUE= .FALSE.
      LSPEEDUP = .FALSE.
      LBSSPLIT = .FALSE.
      LBSCOMPR = .FALSE.
      LHATBUEN = .FALSE.
      LBOPRPRO = .FALSE.
      LIBUFMER = .FALSE.
      LOBUFMER = .FALSE.

!*          1.7    COMMON YOMFDBAC

      LFDBKPR  = .FALSE.

      LFBREVST = .FALSE.
      LFBREVE1 = .FALSE.
      LFBRBLEV = .FALSE.
      LFBREVE2 = .FALSE.
      LFBRSTAT = .FALSE.

      LFBDFLAG = .FALSE.
      LFBDFGFL = .FALSE.
      LFBDANFL = .FALSE.
      LFBDBLFL = .FALSE.
      LFBDDEFL = .FALSE.
      LFBDFIFL = .FALSE.

      LFBDEVST = .FALSE.
      LFBDBLEV = .FALSE.
      LFBDEVE1 = .FALSE.
      LFBDEVE2 = .FALSE.

      LFBDSTAT = .FALSE.

      LFBDQCCO = .FALSE.
      LNEWQCCO = .FALSE.

      LFBDDEPT = .FALSE.
      LFBDFGDE = .FALSE.
      LFBDANDE = .FALSE.
      LFBDUIDE = .FALSE.
      LFBDUHDE = .FALSE.
      LFBDULID = .FALSE.
      LFBDULFD = .FALSE.
      LFBDSIDE = .FALSE.
      LFBDFIDE = .FALSE.

      LEMULDEP = .FALSE.

      LFEEDTPR = .FALSE.
      LFEEDTP  = .FALSE.
      LTHPWTOG = .FALSE.
      LFEEDRA  = .FALSE.

      LPRESAFB = .FALSE.
      LNEWSTTPD= .FALSE.
      LPRESABI = .FALSE.
      LPRESASD = .FALSE.
      LPRESAFG = .FALSE.
      LTO1DVF  = .FALSE.
      LTO1DSF  = .FALSE.
      LTO1DUF  = .FALSE.
      LTOBICF  = .FALSE.
      LPREASFB = .FALSE.
      LPREASBI = .FALSE.
      LPREASSD = .FALSE.
      LPREASFG = .FALSE.
      LAT1DVF  = .FALSE.
      LAT1DSF  = .FALSE.
      LAT1DUF  = .FALSE.
      LATBICF  = .FALSE.
      LSTO1DVT = .FALSE.

      LPRESSFB = .FALSE.
      LNEWSTSPD= .FALSE.
      LPRESSFD = .FALSE.
      LPRESSBI = .FALSE.
      LSS1DUF  = .FALSE.
      LSS1DSF  = .FALSE.
      LSS1DVCF = .FALSE.
      LSS1DVF  = .FALSE.

      LPRESCFB = .FALSE.

      LSINGFBF = .TRUE.

      LNEWSFES = .TRUE.
      LNEWFLST = .TRUE.
      LNBUFRTB = .TRUE.
      LBITSHIF = .TRUE.
      LBUFRCOM = .FALSE.

      LFDBKMUP = .TRUE.
      LFDBKOCC = .TRUE.
      LFDBKDTC = .TRUE.
      LFDBKPOC = .TRUE.
      LFDBKSIC = .TRUE.

      LFBDERRS = .FALSE.
      LFBDFIER = .FALSE.
      LFBDOBER = .FALSE.
      LFBDPEER = .FALSE.
      LFBDREER = .FALSE.
      LFBDFGER = .FALSE.

      LAIREPSQ = .FALSE.
      LSATOBSQ = .FALSE.

!*          1.8    COMMON YOMSIM

      DO JBF = 1 , NMX6HTSL
        LSIMULF(JBF)   = .FALSE.
      ENDDO
      LISIMMER = .FALSE.

!*          1.9    COMMON YOMOCMA

      LOCMAF   = .FALSE.
      LOCM2NCM = .FALSE.
      LNCM2OCM = .FALSE.
      LIOCMMER = .FALSE.
      LOOCMMER = .FALSE.
!*
!-----------------------------------------------------------------------

!        2.       MAKE CMA RUN
!                 ------------

      IF(CDRUN.EQ.'MAKE CMA')                    THEN

!*          2.1    DEFINE THE RUN

        CALL DEFMKCMA
!*
!-----------------------------------------------------------------------

!        3.       TOOLS RUN
!                 ---------

      ELSEIF(CDRUN.EQ.'TOOLS')                  THEN

!*          3.1    DEFINE THE RUN

        CALL DEFTOOLS
!*
!-----------------------------------------------------------------------

!        4.       BUFR FEEDBACK RUN
!                 -----------------

      ELSEIF(CDRUN.EQ.'BUFDBACK')               THEN

!*          4.1    DEFINE THE RUN

        CALL DEFBFDBA
!*
!-----------------------------------------------------------------------

!        5.       OLD CMA FEEDBACK RUN
!                 --------------------

      ELSEIF(CDRUN.EQ.'CMFDBACK')               THEN

!*          5.1    DEFINE THE RUN

        CALL DEFCFDBA
!*
!-----------------------------------------------------------------------

!        6.       UNKNOWN RUN
!                 -----------

      ELSE
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE DEFRUN'')')
        WRITE(NOUT,'('' NOT KNOWN RUN'')')
        WRITE(NOUT,'('' CDRUN= '',A)') CDRUN
        CALL ENDRUN
      ENDIF
!*
!-----------------------------------------------------------------------

!        7.       RETURN
!                 ------

      RETURN
      END SUBROUTINE DEFRUN
