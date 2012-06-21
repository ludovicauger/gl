      SUBROUTINE DEFBFDBA

!**** SUBROUTINE DEFBFDBA - DEFINE CONTROL PARAMETERS FOR BUFR FEEDBACK

!        D. VASILJEVIC  ECMWF     22/2/94

!     PURPOSE
!     -------

!        DEFINE BUFR FEEDBACK RUN CONTROL PARAMETERS

!**   INTERFACE
!     ---------

!        DEFBFDBA IS CALLED FROM

!     METHOD
!     ------

!        DEFAULT VALUES ARE ASSIGNED TO THE MAKE CMA RUN CONTROL
!     PARAMETERS. NAMELIST(S) ARE THEN READ, PERMITTING THE USER
!     TO OVERRIDE THE DEFAULTS. THE NAMELIST VALUES ARE THEN CHECKED
!     FOR CONSISTENCY.

!     EXTERNALS
!     ---------

!        READNL - READ NAMELIST
!        SUCMAD1- DEFINE CMA DDR 1
!        SUCMAD2- DEFINE CMA DDR 2
!        DDRCMA - CMA DDR INFORMATION EXTRACTION
!        ENDRUN - ERROR EXIT ROUTINE

!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXDEP   ,NMXUPD   ,NODEPT   ,NRESUPD  ,
     &            NO1DVLV  ,NO1DVVA  ,NO1DVSLV ,NO1DVLVA ,NO1DVVAA ,
     &            NO1DVSLVA,NO1DVLVS ,NO1DVVAS ,NO1DSLVS ,LICMAMER ,
     &            LOCMAMER ,LMODPRF  ,LMPSATEM ,LTOVSOH  ,LTOPASS  ,
     &            LTO1DVA  ,LTO1DSL  ,LTO1DUL  ,LTOBICO  ,LSSMIOH  ,
     &            LSSPASS  ,LSS1DVA  ,LSS1DSL  ,LSS1DUL  ,LATOVOH  ,
     &            LATPASS  ,LAT1DVA  ,LAT1DSL  ,LAT1DUL  ,LATBICO
      USE YOMOCMA  , ONLY : LIOCMMER ,LOOCMMER
      USE COMBUFR  , ONLY : LCONVF   ,LTOVSF   ,LATOVF   ,LSCATF   ,
     &            LSSMIF   ,LGEOSF   ,LAUXBF   ,LFDBBF   ,LTEMBF   ,
     &            LBUFRFC  ,LBIGVALU ,LSPEEDUP ,LBOPRPRO ,LIBUFMER ,
     &            LOBUFMER ,LBSSPLIT ,LBSCOMPR ,LBFCFAIL ,LBIGVALUE,
     &            NBUFCPKT ,NMXBSTN
      USE YOMSIM   , ONLY : LSIMULF
      USE YOMMKCMA , ONLY : LNOEDGES ,LSURPR   ,LZTCONS  ,LSPEHUM  ,
     &            LQERRFRH ,LQERRFT  ,LQERRFP  ,LSINOSOL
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
     &            NANDAT   ,NANTIM   ,NANCDY   ,NANHOU   ,NANMIN   ,
     &            NMX6HTSL ,NO6HTSL  ,NOBFPTS  ,NOSFPTS  ,NOCFPTS  ,
     &            NOTSL    ,NOCMA    ,NOBF     ,NTIMSL   ,NCENDA   ,
     &            NCENHO   ,OBNLAT   ,OBSLAT   ,OBWLON   ,OBELON   ,
     &            EXNLAT   ,EXSLAT   ,EXWLON   ,EXELON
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
     &                      LSS1DSF  , LSS1DVCF ,LSS1DVF  ,
     &            LPRESCFB ,LSINGFBF ,
     &            LNEWSFES ,LNEWFLST ,LNBUFRTB ,LBITSHIF ,LBUFRCOM ,
     &            LFDBKMUP ,LFDBKOCC ,
     &            LFDBKDTC ,LFDBKPOC ,LFDBKSIC ,LFBDERRS ,LFBDFIER ,
     &            LFBDOBER ,LFBDPEER ,LFBDREER ,LFBDFGER ,
     &            LAIREPSQ ,LSATOBSQ
      USE PARDIA   , ONLY : JPMXSRLL
      USE COMDIA   , ONLY : LOPRCMA  ,LOPRBUFR ,LDATCO   ,LCONVER  ,
     &            LCONTEP  ,LRMS     ,RDINLAT  ,RDISLAT  ,RDIWLON  ,
     &            RDIELON  ,NOCTRQ   ,NBURAN1  ,NBURAN2  ,NSKIPBR
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"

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

      NO6HTSL  =  1
      NOBFPTS  =  7
      NOSFPTS  =  0
      NOCFPTS  =  0
      NOTSL    =  1
      NOCMA    =  1
      NOBF     =  1

!*          1.2    OBS. INPUT DEFINITION

      DO JBF = 1 , NMX6HTSL
        LCONVF (JBF) =.FALSE.
        LTOVSF (JBF) =.FALSE.
        LATOVF (JBF) =.FALSE.
        LSCATF (JBF) =.FALSE.
        LSSMIF (JBF) =.FALSE.
        LGEOSF (JBF) =.FALSE.
        LAUXBF (JBF) =.FALSE.
        LSIMULF(JBF) =.FALSE.
      ENDDO
      LFDBBF  =.TRUE.
      LTEMBF  =.TRUE.

!*          1.3    OBS. PARAMETERS CONVERSION

      LSURPR  =.TRUE.
      LZTCONS =.TRUE.
      LSPEHUM =.TRUE.
      LQERRFRH=.TRUE.
      LQERRFT =.FALSE.
      LQERRFP =.FALSE.

!*          1.4    SWITCHES TO DETERMINE WHICH CMA OBS./CODE TYPES
!                  TO EXTRACT


!*          1.4.1  OBS. TYPE SYNOP AND ITS CODE TYPES

      LSYNOP  =.TRUE.
      LCD011  =.TRUE.
      LCD014  =.TRUE.
      LCD021  =.TRUE.
      LCD022  =.TRUE.
      LCD023  =.TRUE.
      LCD024  =.TRUE.

!*          1.4.2  OBS. TYPE AIREP AND ITS CODE TYPES

      LAIREP  =.TRUE.
      LCD041  =.TRUE.
      LCD141  =.TRUE.
      LCD142  =.TRUE.
      LCD144  =.TRUE.
      LCD145  =.TRUE.
      LCD241  =.TRUE.

!*          1.4.3  OBS. TYPE SATOB AND ITS CODE TYPES

      LSATOB  =.TRUE.
      LCD088  =.TRUE.
      LCD089  =.TRUE.
      LCD090  =.TRUE.
      LCD188  =.FALSE.

!*          1.4.4  OBS. TYPE DRIBU AND ITS CODE TYPES

      LODRIBU =.TRUE.
      LCD063  =.TRUE.
      LCD064  =.TRUE.
      LCD165  =.TRUE.
      LCD160  =.FALSE.

!*          1.4.5  OBS. TYPE TEMP AND ITS CODE TYPES

      LTEMP   =.TRUE.
      LCD035  =.TRUE.
      LCD036  =.TRUE.
      LCD037  =.TRUE.
      LCD135  =.TRUE.
      LCD039  =.TRUE.
      LCD040  =.TRUE.
      LCD137  =.FALSE.

!*          1.4.6  OBS. TYPE PILOT AND ITS CODE TYPES

      LOPILOT =.TRUE.
      LCD032  =.TRUE.
      LCD033  =.TRUE.
      LCD034  =.TRUE.

!*          1.4.7  OBS. TYPE SATEM AND ITS CODE TYPES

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

!*          1.4.8  OBS. TYPE PAOB AND ITS CODE TYPES

      LOPAOB  =.TRUE.
      LCD180  =.TRUE.

!*          1.4.9  OBS. TYPE SCAT AND ITS CODE TYPES

      LSCATT  =.TRUE.
      LCD008  =.TRUE.
      LCD122  =.TRUE.
      LCD210SC=.TRUE.

!*          1.4.10 OBS. TYPE RAW RADIANCE AND ITS CODE TYPES

      LRARAD  =.FALSE.
      LCD001  =.FALSE.

!*          1.5    DATA EXCLUSION AREA
!                  (COUPLED WITH OBS. TYPE SWITCHES)

      EXNLAT =  90.
      EXSLAT = -90.
      EXWLON =-180.
      EXELON = 180.

!*          1.6    OBSERVATION EXTRACTION AREA

      OBNLAT =  90.
      OBSLAT = -90.
      OBWLON =-180.
      OBELON = 180.

!*          1.7    DIAGNOSTICS REQUESTED?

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

!*          1.8    TIME SLOT PARAMETERS


!*          1.9    NO. OF UPDATES AND ADDITIONAL DEPARTURES

      NODEPT   =  1
      NRESUPD  =  1

      NO1DVLV  = 40
      NO1DVVA  =  5
      IO1DVVA  =  NO1DVVA
      NO1DVSLV = 16

      NO1DVLVA = 40
      NO1DVVAA =  5
      IO1DVVAA =  NO1DVVAA
      NO1DVSLVA= 16

      NO1DVLVS = 40
      NO1DVVAS =  7
      NO1DSLVS = 15

!*          1.10   ANALYSIS DATE/TIME

      NANDAT = 999999
      NANTIM = 999999

!*          1.11   DEPARTURE LIST

!     NDEPLISL=639
!     DO 1111 JDEPL = 0,NDEPLISL
!     NDEPLIST(JDEPL) = 0
!1111 CONTINUE

!*          1.12   BUFR FORMAT CHECKING

      LBUFRFC  = .TRUE.
      LBFCFAIL = .TRUE.
      LBIGVALU = .FALSE.
      LBIGVALUE= .TRUE.
      LSPEEDUP = .TRUE.
      LBSSPLIT = .FALSE.
      LBSCOMPR = .FALSE.
      LBOPRPRO = .FALSE.

!*          1.13   CMA/BUFR OBS. MEMORY RESIDENT

      LICMAMER= .FALSE.
      LIBUFMER= .FALSE.
      LIOCMMER= .FALSE.
      LOCMAMER= .FALSE.
      LOOCMMER= .FALSE.
      LOBUFMER= .FALSE.

!*          1.14   FEEDBACK PARAMETERS

      LFDBKPR  = .FALSE.

      LFBREVST = .TRUE.
      LFBREVE1 = .TRUE.
      LFBRBLEV = .TRUE.
      LFBREVE2 = .TRUE.
      LFBRSTAT = .TRUE.

      LFBDFLAG = .TRUE.
      LFBDFGFL = .TRUE.
      LFBDANFL = .TRUE.
      LFBDBLFL = .TRUE.
      LFBDDEFL = .TRUE.
      LFBDFIFL = .TRUE.

      LFBDEVST = .TRUE.
      LFBDEVE1 = .TRUE.
      LFBDBLEV = .TRUE.
      LFBDEVE2 = .TRUE.
      LFBDSTAT = .TRUE.

      LFBDQCCO = .TRUE.
      LNEWQCCO = .TRUE.

      LFBDDEPT = .TRUE.
      LFBDFGDE = .TRUE.
      LFBDANDE = .TRUE.
      LFBDUIDE = .FALSE.
      LFBDUHDE = .TRUE.
      LFBDULID = .TRUE.
      LFBDULFD = .TRUE.
      LFBDSIDE = .TRUE.
      LFBDFIDE = .TRUE.

      LEMULDEP = .FALSE.

      LFEEDTPR = .TRUE.
      LFEEDTP  = .TRUE.
      LTHPWTOG = .TRUE.
      LFEEDRA  = .TRUE.

      LPRESAFB = .TRUE.
      LNEWSTTPD= .FALSE.
      LPRESABI = .TRUE.
      LPRESASD = .TRUE.
      LPRESAFG = .TRUE.
      LTO1DVF  = .TRUE.
      LTO1DSF  = .TRUE.
      LTO1DUF  = .TRUE.
      LTOBICF  = .TRUE.

      LPREASFB = .TRUE.
      LPREASBI = .FALSE.
      LPREASSD = .FALSE.
      LPREASFG = .FALSE.
      LAT1DVF  = .FALSE.
      LAT1DSF  = .FALSE.
      LAT1DUF  = .FALSE.
      LATBICF  = .TRUE.

      LSTO1DVT = .FALSE.

      LPRESSFB = .FALSE.
      LNEWSTSPD= .FALSE.
      LPRESSFD = .TRUE.
      LPRESSBI = .TRUE.
      LSS1DUF  = .TRUE.
      LSS1DSF  = .TRUE.
      LSS1DVCF = .TRUE.
      LSS1DVF  = .TRUE.

      LPRESCFB = .TRUE.

      LSINGFBF = .FALSE.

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

      LFBDERRS = .TRUE.
      LFBDFIER = .TRUE.
      LFBDOBER = .TRUE.
      LFBDPEER = .TRUE.
      LFBDREER = .TRUE.
      LFBDFGER = .TRUE.

      LAIREPSQ = .FALSE.
      LSATOBSQ = .FALSE.
!*
!-----------------------------------------------------------------------

!        2.        CMA VARIABLE SELECTION
!                  ----------------------

!*
!-----------------------------------------------------------------------

!        3.        BUFR VARIABLE SELECTION
!                  -----------------------

!*
!-----------------------------------------------------------------------

!        4.        OVERRIDE DEFAULT VALUES
!                  -----------------------


!*          4.1    OVERRIDE GLOBAL PARAMETERS VALUES

      CALL READNL('NAMGLP')

!*          4.2    OVERRIDE BUFR FEEDBACK VALUES

      CALL READNL('NAMFDBAC')

!*          4.3    OVERRIDE DIAGNOSTICS VALUES

      CALL READNL('NAMDIA')

!*          4.4    OVERRIDE BUFR VALUES

      CALL READNL('NAMBUFR')

!*          4.5    OVERRIDE CMA VALUES

      CALL READNL('NAMCMA')

!*          4.6    GET SOME PARAMETERS FROM CMA DDR (BUT FIRST DEFINE
!                  DDRs)

      CALL SUCMAD1
      CALL SUCMAD2
      CALL DDRCMA
!*
!-----------------------------------------------------------------------

!        5.        ADJUST AND CROSS CHECK VALUES
!                  -----------------------------


!*          5.0    RUN PARMAETERS: DATE, TIME AND ANAL. TYPE


!*          5.0.1  ANAL. TYPE

      IF(LCANARI)      THEN
        WRITE(NOUT,'(''0ERROR IN DEFBFDBA'')')
        WRITE(NOUT,'('' THERE IS NO BUFR FEEDBACK FOR CANARI'')')
        CALL ENDRUN
      ENDIF

!*          5.0.2  DATE AND TIME

      IF(NANDAT.EQ.999999.OR.
     &   NANTIM.EQ.999999    )     THEN
        WRITE(NOUT,9901)
        WRITE(NOUT,'('' INVALID ANALYSIS DATE/TIME'')')
        WRITE(NOUT,'('' NANDAT = '',I10)') NANDAT
        WRITE(NOUT,'('' NANTIM = '',I10)') NANTIM
      ENDIF

!*          5.0.2.1CENTURY DAY

      IRET   = 0
      NANCDY = IYMD2CD(NANDAT,IRET)
      IF(IRET.NE.0)     THEN
        WRITE(NOUT,'(''0DEFBFDBA; ERROR: '',I10,
     &               '' IN IYMD2CD'')') IRET
        CALL ENDRUN
      ENDIF

!*          5.0.2.2ANALYSIS HOUR AND MINUTE

      NANHOU = NANTIM / 10000
      NANMIN = NANHOU * 60

!*          5.1    ADJUST VALUES OF LATS AND LONS

      ZEPSMAC=1.E-10
      OBNLAT  = OBNLAT  + ZEPSMAC
      OBSLAT  = OBSLAT  - ZEPSMAC
      OBWLON  = OBWLON  - ZEPSMAC
      OBELON  = OBELON  + ZEPSMAC
      EXNLAT  = EXNLAT  + ZEPSMAC
      EXSLAT  = EXSLAT  - ZEPSMAC
      EXWLON  = EXWLON  - ZEPSMAC
      EXELON  = EXELON  + ZEPSMAC
      IF(LOPRBUFR.OR.LOPRCMA)             THEN
        RDINLAT = RDINLAT + ZEPSMAC
        RDISLAT = RDISLAT - ZEPSMAC
        RDIWLON = RDIWLON - ZEPSMAC
        RDIELON = RDIELON + ZEPSMAC
      ENDIF

!*          5.2    CHECK FOR VALID OBSERVATION EXTRACTION AREA BOUNDARY

      IF(OBNLAT .GT.  90.01 .OR. OBNLAT .LT. -90.01 .OR.
     &   OBSLAT .GT.  90.01 .OR. OBSLAT .LT. -90.01 .OR.
     &   OBWLON .LT.-180.01 .OR. OBWLON .GT. 180.01 .OR.
     &   OBELON .LT.-180.01 .OR. OBELON .GT. 180.01     ) THEN
        WRITE(NOUT,9901)
        WRITE(NOUT,'('' INVALID OBSERVATION AREA BOUNDARY'')')
        WRITE(NOUT,'('' OBNLAT  = '',F20.6)') OBNLAT 
        WRITE(NOUT,'('' OBSLAT  = '',F20.6)') OBSLAT 
        WRITE(NOUT,'('' OBWLON  = '',F20.6)') OBWLON 
        WRITE(NOUT,'('' OBELON  = '',F20.6)') OBELON 
        CALL ENDRUN
      ENDIF

!*          5.3    CHECK FOR EMPTY OBSERVATION EXTRACTION AREA

      IF(OBNLAT .LE.OBSLAT  .OR. OBWLON .EQ.OBELON ) THEN
        WRITE(NOUT,9902)
        WRITE(NOUT,'('' OBSERVATION AREA EMPTY'',/,
     &   '' NO OBSERVATIONS WILL BE USED'',
     &   '' IN THE ANALYSIS'')')
        WRITE(NOUT,'('' OBNLAT  = '',F20.6)') OBNLAT 
        WRITE(NOUT,'('' OBSLAT  = '',F20.6)') OBSLAT 
        WRITE(NOUT,'('' OBWLON  = '',F20.6)') OBWLON 
        WRITE(NOUT,'('' OBELON  = '',F20.6)') OBELON 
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

        IF(EXNLAT .GT.  90.01 .OR. EXNLAT .LT. -90.01.OR.
     &   EXSLAT .GT.  90.01. OR. EXSLAT .LT. -90.01.OR.
     &   EXWLON .GT. 180.01. OR. EXWLON .LT.-180.01.OR.
     &   EXELON .GT. 180.01. OR. EXELON .LT.-180.01    )     THEN
          WRITE(NOUT,9901)
          WRITE(NOUT,'(''0INVALID EXCLUSION AREA BOUNDARY'')')
          WRITE(NOUT,'('' EXNLAT  = '',F20.6)') EXNLAT 
          WRITE(NOUT,'('' EXSLAT  = '',F20.6)') EXSLAT 
          WRITE(NOUT,'('' EXWLON  = '',F20.6)') EXWLON 
          WRITE(NOUT,'('' EXELON  = '',F20.6)') EXELON 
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
          LOPRCMA=.FALSE.
        ENDIF
      ENDIF

!*          5.6    CHECK FOR VALID NO. OF DEPARTURES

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

!*          5.8    CHECK FOR (TOVS/ATOVS) NO. OF 1D VAR
!                  UPPERAIR VARIABLES

      IF(NO1DVVA.GT.IO1DVVA) THEN
        WRITE(NOUT,'(''0WARNING IN DEFBFDBA'')')
        WRITE(NOUT,'('' NO. OF TOVS 1D VAR VARIABLES         :'',I5)')
     &                  NO1DVVA
        WRITE(NOUT,'('' EXPECTED NO. OF TOVS 1D VAR VARIABLES:'',I5)')
     &                  IO1DVVA
        WRITE(NOUT,'('' THEREFORE IT MAY NOT DO IT CORRECTLY'')')
        WRITE(NOUT,'('' OZONE NOT ACCOUNTED FOR CORRECTLY'')')
      ENDIF
      IF(NO1DVVAA.GT.IO1DVVAA) THEN
        WRITE(NOUT,'(''0WARNING IN DEFBFDBA'')')
        WRITE(NOUT,'('' NO. OF ATOVS 1D VAR VARIABLES         :'',I5)')
     &                  NO1DVVAA
        WRITE(NOUT,'('' EXPECTED NO. OF ATOVS 1D VAR VARIABLES:'',I5)')
     &                  IO1DVVAA
        WRITE(NOUT,'('' THEREFORE IT MAY NOT DO IT CORRECTLY'')')
        WRITE(NOUT,'('' OZONE NOT ACCOUNTED FOR CORRECTLY'')')
      ENDIF

!*          5.9    CHECK FOR VALID PRESENCE OF OPTIONAL HEADERS FOR
!                  TOVS/SSMI/TRMM/LEVEL-1C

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
          WRITE(NOUT,'('' SSMI EXTENDED OPTIONAL HEADER'',
     &     '' NOT ASKED FOR, BUT THE CONTENT IS'')')
          CALL ENDRUN
        ENDIF
      ENDIF

!*          5.9.3  LEVEL-1C

      IF(LATOVOH)           THEN
        IF(.NOT.LATPASS.AND.
     &   .NOT.LAT1DVA.AND.
     &   .NOT.LAT1DSL.AND.
     &   .NOT.LAT1DUL.AND.
     &   .NOT.LATBICO.AND.
     &   .NOT.LLMPROF     ) THEN
          WRITE(NOUT,'(''0INVALID REQUEST'')')
          WRITE(NOUT,'('' LEVEL-1C EXTENDED OPTIONAL HEADER ASKED FOR'',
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
          WRITE(NOUT,'('' LEVEL-1C EXTENDED OPTIONAL HEADER NOT ASKED'',
     &     '' FOR, BUT THE CONTENT IS'')')
          CALL ENDRUN
        ENDIF
      ENDIF

!*          5.9.4  BUFR COMPRESSION (ONLY SATELLITE AND AIRCRAFT ARE
!                  FULLY PREPARED FOR COMPRESSION); PRIMITIVE CHECK

      IF(LBUFRCOM)    THEN
        DO JC = 0 , NMXBSTN
          IF(NBUFCPKT(JC).GT.1)   THEN
            LLAIREP = .FALSE.
            LLSATOB = .FALSE.
            LLSATEM = .FALSE.
            LLERSSM = .FALSE.
!
            IF(JC.EQ.  0.OR.JC.EQ. 51.OR.JC.EQ. 53.OR.
     &         JC.EQ. 54.OR.JC.EQ. 55             .OR.
     &         JC.EQ. 61.OR.JC.EQ. 62.OR.JC.EQ. 65.OR.
     &         JC.EQ. 71.OR.JC.EQ. 72.OR.JC.EQ. 75.OR.
     &         JC.EQ.129                              ) LLSATEM= .TRUE.
!
            IF(JC.EQ. 82.OR.JC.EQ. 87                ) THEN
              IF(LSATOBSQ) THEN
                                                       LLSATOB = .TRUE.
              ELSE
                NBUFCPKT(JC) = 1
                WRITE(NOUT,'(''0INVALID REQUEST'')')
                WRITE(NOUT,'('' BUFR COMPRESSION ASKED SATOB'',
     &                       '' BUT NOT FOR SQUARE REPORTS,'',
     &                       '' HENCE SWITCHED OFF'')')
                GO TO 5941
              ENDIF
            ENDIF
!
            IF(JC.GE.142.AND.JC.LE.145.AND.LAIREPSQ  ) THEN
              IF(LAIREPSQ) THEN
                                                       LLAIREP = .TRUE.
              ELSE
                NBUFCPKT(JC) = 1
                WRITE(NOUT,'(''0INVALID REQUEST'')')
                WRITE(NOUT,'('' BUFR COMPRESSION ASKED AIREP'',
     &                       '' BUT NOT FOR SQUARE REPORTS,'',
     &                       '' HENCE SWITCHED OFF'')')
                GO TO 5941
              ENDIF
            ENDIF
!
            IF(JC.EQ.  8.OR.(JC.GE.122.AND.JC.LE.127)) LLERSSM = .TRUE.
!
            IF(LLSATEM.OR.LLAIREP.OR.LLSATOB.OR.LLERSSM) THEN
              GO TO 5941
            ELSE
              NBUFCPKT(JC) = 1
              WRITE(NOUT,'(''0INVALID REQUEST'')')
              WRITE(NOUT,'('' BUFR COMPRESSION ASKED FOR'')')
              WRITE(NOUT,'('' BUFR SUBTYPE: '',I10)') JC
              WRITE(NOUT,'('' AND IT IS NOT PREPARED FOR,'',
     &                     '' HENCE SWITCHED OFF'')')
            ENDIF
          ENDIF
 5941     CONTINUE
        ENDDO
      ENDIF
!*
!-----------------------------------------------------------------------

!        6.       RETURN
!                 ------

      RETURN

 9901 FORMAT('0ERROR IN SUBROUTINE DEFBFDBA')
 9902 FORMAT(///,'***   ***   ***   ***   ***   ***   ***   ***',///)

      END SUBROUTINE DEFBFDBA
