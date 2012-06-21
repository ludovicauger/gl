      SUBROUTINE PRAMBMKC

!**** SUBROUTINE PRAMBMKC - PRINT THE PREAMBLE FOR MAKE CMA

!        D. VASILJEVIC   ECMWF     28/9/94

!     PURPOSE
!     -------

!        PRINT THE PREAMBLE TO THE DATA ASSIMILATION
!     PRE-PROCESSING MAKECMA RUN

!**   INTERFACE
!     ---------


!        PRAMBMKC IS CALLED FROM PREAMB

!     METHOD
!     ------

!        THE DATE AND TIME OF EXECUTION ARE PRINTED. THE USER MAY SUPPLY
!     ANY NUMBER OF RUN COMMENT CARDS, TERMINATED BY A CARD WITH 'END'
!     IN COLUMNS 1-3, AND THESE ARE READ AND LISTED. THE ANALYSIS DATE,
!     TIME AND RESOLUTION ARE PRINTED, FOLLOWED BY THE OTHER RUN
!     CONTROL PARAMETERS.

!     EXTERNALS
!     ---------


!-----------------------------------------------------------------------



      USE YOMCMA   , ONLY : NODEPT   ,NRESUPD  ,NO1DVLV  ,NO1DVVA  ,
     &            NO1DVSLV ,NO1DVLVA ,NO1DVVAA ,NO1DVSLVA,NO1DVLVS ,
     &            NO1DVVAS ,NO1DSLVS ,NOMODLV  ,NOMODUV  ,NOMODSV  ,
     &            LMODPRF  ,LMPSYNOP ,LMPAIREP ,LMPSATOB ,LMPDRIBU ,
     &            LMPTEMP  ,LMPPILOT ,LMPSATEM ,LMPPAOB  ,LMPSCAT  ,
     &            LMPRRAWR ,LTOVSOH  ,LTOPASS  ,LTO1DVA  ,LTO1DSL  ,
     &            LTO1DUL  ,LTOBICO  ,LSSMIOH  ,LSSPASS  ,LSS1DVA  ,
     &            LSS1DSL  ,LSS1DUL  ,LATOVOH  ,LATPASS  ,LAT1DVA  ,
     &            LAT1DSL  ,LAT1DUL  ,LATBICO
      USE YOMOCMA  , ONLY : LOCMAF
      USE COMBUFR  , ONLY : LCONVF   ,LTOVSF   ,LATOVF   ,LSCATF   ,
     &            LSSMIF   ,LGEOSF   ,LAUXBF   ,LBUFRFC  ,LBIGVALU ,
     &            LSPEEDUP ,LBOPRPRO ,LBSSPLIT ,LBSCOMPR ,LHATBUEN ,
     &            NBUFRED  ,NPBUFRE  ,LBFCFAIL ,LBIGVALUE
      USE YOMSIM   , ONLY : LSIMULF
      USE YOMSSMI  , ONLY : NSSMISKI ,LSSMITHI
      USE YOMMKCMA , ONLY : LNOEDGES ,LTENDCOR ,LERRPERS ,LIFDBACK ,
     &            LIFSCOMM ,LSCATINT ,LSINOSOL ,LSCATTHI ,LTOTSCTH ,
     &            NTHINSCA ,NOSORTSL ,LBIASCV  ,LTBIASC  ,LHBIASC  ,
     &            LBIASCVO
      USE YOMGLP   , ONLY : L3DVAR   ,L3DFGAT  ,LINCREM  ,LCANARI  ,
     &            LSYNOP   ,LCD011   ,LCD014   ,LCD021   ,LCD022   ,
     &            LCD023   ,LCD024   ,LAIREP   ,LCD041   ,LCD141   ,
     &            LCD142   ,LCD144   ,LCD145   ,LCD241   ,LSATOB   ,
     &            LCD088   ,LCD188   ,LODRIBU  ,LCD063   ,LCD064   ,
     &            LCD165   ,LCD160   ,LTEMP    ,LCD035   ,LCD036   ,
     &            LCD037   ,LCD135   ,LCD137   ,LCD039   ,LCD040   ,
     &            LOPILOT  ,LCD032   ,LCD033   ,LCD034   ,LSATEM   ,
     &            LCD086   ,LCD186   ,LCD185   ,LCD184   ,LCD200   ,
     &            LCD201   ,LCD202   ,LCD210   ,LCD211   ,LCD212   ,
     &            LCD215   ,LOPAOB   ,LCD180   ,LSCATT   ,LCD008   ,
     &            LCD122   ,LCD210SC ,LRARAD   ,LCD001   ,NANDAT   ,
     &            NANTIM   ,NTBMAR   ,NTFMAR   ,N4DMIN   ,NO6HTSL  ,
     &            NOBFPTS  ,NOSFPTS  ,NOCFPTS  ,NOTSL    ,NOCMA    ,
     &            NOBF     ,NTIMSL   ,NCENDA   ,NCENHO   ,OBNLAT   ,
     &            OBSLAT   ,OBWLON   ,OBELON   ,EXNLAT   ,EXSLAT   ,
     &            EXWLON   ,EXELON
      USE PARDIA   , ONLY : JPMXSRLL
      USE COMDIA   , ONLY : LOPRCMA  ,LOPRCMD  ,LOPRBUFR ,RDINLAT  ,
     &            RDISLAT  ,RDIWLON  ,RDIELON  ,NOCTRQ   ,NBURAN1  ,
     &            NBURAN2  ,NSKIPBR
      USE YOMLVLY  , ONLY : LOBTHLAY ,LOBPWLAY ,NOTHLAY  ,NOPWLAY  ,
     &            TTHLAY   ,BTHLAY   ,TPWLAY   ,BPWLAY
      USE YOMERR   , ONLY : LERRTHI  ,LERRPWC  ,LRHERRMO ,LPERERCO ,
     &            LFINERCO
      USE YOMLIM   , ONLY : NCENYEAL
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
!*
!-----------------------------------------------------------------------

!        1.       PRESET
!                 ------

!*
!-----------------------------------------------------------------------

!        2.       MAKE CMA PREAMBLE
!                 -----------------


!*          2.1   TYPE OF MAKE CMA


!*          2.1.1 3D/4D RUN

      IF(LCANARI)        THEN
        WRITE(NOUT,'(''0PREPARATION FOR CANARI ANALYSIS'',
     &   '' RUN'')')
      ELSE
        IF(L3DVAR)         THEN
          WRITE(NOUT,'(''0PREPARATION FOR 3D VARIATIONAL ANALYSIS'',
     &     '' RUN'')')
          IF(L3DFGAT)        THEN
            WRITE(NOUT,'('' WITH FGAT'')')
          ENDIF
        ELSE
          WRITE(NOUT,'(''0PREPARATION FOR 4D VARIATIONAL ANALYSIS'',
     &     '' RUN'')')
          WRITE(NOUT,'('' 4D TIME PERIOD:'',I10)') N4DMIN
          IF(N4DMIN .NE. (NTFMAR - NTBMAR)) THEN
            WRITE(NOUT,'('' *** WARNING: 4D TIME PERIOD '',
     &       '' NOT CONSISTENT WITH FWD/BKWD MARGINES'')')
          ENDIF
        ENDIF
      ENDIF

      WRITE(NOUT,'(''0ANALYSIS DATE: '',I10)') NANDAT
      WRITE(NOUT,'('' ANALYSIS TIME: '',I10)') NANTIM
      WRITE(NOUT,'('' BACKWARD TIME MARGINE:'',I10)') NTBMAR
      WRITE(NOUT,'('' FORWARD TIME MARGINE :'',I10)') NTFMAR

!*          2.1.2 INCREMENTAL RUN

      IF(LINCREM)        THEN
        WRITE(NOUT,'(''0INCREMENTAL APPROACH'')')
        WRITE(NOUT,'('' WITH NO. OF PLANNED UPDATES:'',I5)')
     &   NRESUPD
      ENDIF

!*          2.1.3 ADDITIONAL DEPARTURES

      WRITE(NOUT,'(''0NO. ADDITIONAL DEPARTURES AVAILABLE:'',I5)')
     &                   NODEPT

!*          2.1.4 MULTIPLE/SINGLE FILE(S)

      IF(NOCMA.GT.1)    THEN
        WRITE(NOUT,'('' WITH MULTIPLE CMA FILES'')')
      ELSE
        WRITE(NOUT,'('' WITH SINGLE CMA FILE'')')
      ENDIF

!*          2.1.5 TIME EDGES

      IF(LNOEDGES)      THEN
        WRITE(NOUT,'('' WITH EDGES (TIME) NOT INCLUDED'')')
      ELSE
        WRITE(NOUT,'('' WITH EDGES (TIME) INCLUDED'')')
      ENDIF

!*          2.1.6 NO. OF 1D VAR RETRIEVED LEVELS

      WRITE(NOUT,'(''0NO. OF 1D VAR (TOVS) RETRIEVED LEVELS :''
     &,               I5)') NO1DVLV
      WRITE(NOUT,'(''0NO. OF 1D VAR (LEVEL-1C) RETRIEVED LEVELS:''
     &,               I5)') NO1DVLVA
      WRITE(NOUT,'(''0NO. OF 1D VAR (SSMI/TRMM) RETRIEVED LEVELS :''
     &,               I5)') NO1DVLVS

!*          2.1.7 NO. OF 1D VAR UPPERAIR RETRIEVED VARIABLES

      WRITE(NOUT,'(''0NO. OF 1D VAR (TOVS) UPPERAIR RETRIEVED VAR. :''
     &,               I5)') NO1DVVA
      WRITE(NOUT,'(''0NO. OF 1D VAR (LEVEL-1C) U.AIR RETRIEVED VAR.:''
     &,               I5)') NO1DVVAA
      WRITE(NOUT,'(''0NO. OF 1D VAR (SSMI/TRMM) UPPERAIR RETRIEVED''
     &,            '' VAR. :''I5)') NO1DVVAS

!*          2.1.8 NO. OF 1D VAR SINGLE LEVEL RETRIEVED VARIABLES,

      WRITE(NOUT,'(''0NO. OF 1D VAR (TOVS) SINGLE LEVEL RETRIEVED''
     &,            '' VAR. :'',I5)') NO1DVSLV
      WRITE(NOUT,'(''0NO. OF 1D VAR (LEVEL-1C) SGL LEVEL RETRIEVED''
     &,            '' VAR.:'',I5)')  NO1DVSLVA
      WRITE(NOUT,'(''0NO. OF 1D VAR SINGLE (SSMI/TRMM) LEVEL''
     &,            '' RETRIEVED VAR. :'',I5)') NO1DSLVS

!*          2.1.9 MODEL PROFILE

      IF(LMODPRF)          THEN
        WRITE(NOUT,'(''0MODEL PROFILES AT OBS. POINTS ASKED FOR:'')')
        IF(LMPSYNOP)         THEN
          WRITE(NOUT,'('' SYNOP OBS.'')')
        ENDIF
        IF(LMPAIREP)         THEN
          WRITE(NOUT,'('' AIREP OBS.'')')
        ENDIF
        IF(LMPSATOB)         THEN
          WRITE(NOUT,'('' SATOB OBS.'')')
        ENDIF
        IF(LMPDRIBU)         THEN
          WRITE(NOUT,'('' DRIBU OBS.'')')
        ENDIF
        IF(LMPTEMP )         THEN
          WRITE(NOUT,'('' TEMP OBS.'')')
        ENDIF
        IF(LMPPILOT)         THEN
          WRITE(NOUT,'('' PILOT OBS.'')')
        ENDIF
        IF(LMPSATEM)         THEN
          WRITE(NOUT,'('' SATEM OBS.'')')
        ENDIF
        IF(LMPPAOB )         THEN
          WRITE(NOUT,'('' PAOB OBS.'')')
        ENDIF
        IF(LMPSCAT )         THEN
          WRITE(NOUT,'('' SCAT OBS.'')')
        ENDIF
        IF(LMPRRAWR)         THEN
          WRITE(NOUT,'('' RAW RAD. OBS.'')')
        ENDIF

        WRITE(NOUT,'('' NO. OF MODEL:'')')
        WRITE(NOUT,'(''   LEVELS            :'',I5)') NOMODLV
        WRITE(NOUT,'(''   UPPERAIR VARIABLES:'',I5)') NOMODUV
        WRITE(NOUT,'(''   SURFACE VARIABLES :'',I5)') NOMODSV
      ELSE
        WRITE(NOUT,'(''0MODEL PROFILES AT OBS. POINTS NOT ASKED'',
     &   '' FOR'')')
      ENDIF

!*          2.1.10 TOVS/SSMI/TRMM/LEVEL-1C EXTENDED OPTIONAL HEADER

      IF(LTOVSOH)          THEN
        WRITE(NOUT,'(''0EXTENDED TOVS OPTIONAL HEADER TO BE'',
     &   '' INCLUDED WITH:'')')
        IF(LTOPASS)          THEN
          WRITE(NOUT,'(''    PASS ON PARAMETERS'')')
        ENDIF
        IF(LTO1DVA)          THEN
          WRITE(NOUT,'(''    1D VAR RELATED PARAMETERS'')')
        ENDIF
        IF(LTO1DSL)          THEN
          WRITE(NOUT,'(''    1D VAR SINGLE LEVEL PARAMETERS'')')
        ENDIF
        IF(LTO1DUL)          THEN
          WRITE(NOUT,'(''    1D VAR UPPER LEVEL PARAMETERS'')')
        ENDIF
        IF(LTOBICO)          THEN
          WRITE(NOUT,'(''    BIAS CORRECTION SECTION'')')
        ENDIF
      ELSE
        WRITE(NOUT,'(''0EXTENDED TOVS OPTIONAL HEADER NOT TO BE'',
     &   '' INCLUDED'')')
      ENDIF
      IF(LSSMIOH)          THEN
        WRITE(NOUT,'(''0EXTENDED SSMI/TRMM OPTIONAL HEADER TO BE'',
     &   '' INCLUDED WITH:'')')
        WRITE(NOUT,'(''    MANDATORY PART'')')
        IF(LSSPASS)          THEN
          WRITE(NOUT,'(''    PASS ON PARAMETERS'')')
        ENDIF
        IF(LSS1DVA)          THEN
          WRITE(NOUT,'(''    1D VAR RELATED PARAMETERS'')')
        ENDIF
        IF(LSS1DSL)          THEN
          WRITE(NOUT,'(''    1D VAR SINGLE LEVEL PARAMETERS'')')
        ENDIF
        IF(LSS1DUL)          THEN
          WRITE(NOUT,'(''    1D VAR UPPER LEVEL PARAMETERS'')')
        ENDIF
      ELSE
        WRITE(NOUT,'(''0EXTENDED SSMI OPTIONAL HEADER NOT TO BE'',
     &   '' INCLUDED'')')
      ENDIF
      IF(LATOVOH)          THEN
        WRITE(NOUT,'(''0EXTENDED LEVEL-1C OPTIONAL HEADER TO BE'',
     &   '' INCLUDED WITH:'')')
        IF(LATPASS)          THEN
          WRITE(NOUT,'(''    PASS ON PARAMETERS'')')
        ENDIF
        IF(LAT1DVA)          THEN
          WRITE(NOUT,'(''    1D VAR RELATED PARAMETERS'')')
        ENDIF
        IF(LAT1DSL)          THEN
          WRITE(NOUT,'(''    1D VAR SINGLE LEVEL PARAMETERS'')')
        ENDIF
        IF(LAT1DUL)          THEN
          WRITE(NOUT,'(''    1D VAR UPPER LEVEL PARAMETERS'')')
        ENDIF
        IF(LATBICO)          THEN
          WRITE(NOUT,'(''    BIAS CORRECTION SECTION'')')
        ENDIF
      ELSE
        WRITE(NOUT,'(''0EXTENDED LEVEL-1C OPTIONAL HEADER NOT TO BE'',
     &   '' INCLUDED'')')
      ENDIF

!*          2.2   INPUT OBS. FILES

      WRITE(NOUT,'(''0OBSERVATIONS INPUT:'')')

!*          2.2.1 NO. OF TIME SLOTS

      WRITE(NOUT,'(''    NO. OF INPUT 6HR TIME SLOTS:'',I5)') NO6HTSL
      WRITE(NOUT,'(''    NO. OF INPUT FILES PER TIME SLOT:'')')
      WRITE(NOUT,'(''    BUFR     :'',I5)') NOBFPTS
      WRITE(NOUT,'(''    SIM. OBS.:'',I5)') NOSFPTS
      WRITE(NOUT,'(''    OLD CMA  :'',I5)') NOCFPTS

!*          2.2.2 OBS. FILES


!*          2.2.2.1 CONVENTIONAL OBS. FILE

      DO JBF = 1 , NO6HTSL
        IF(LCONVF(JBF))       THEN
          WRITE(NOUT,'(''    CONVENTIONAL OBSERVATIONS FILE:'',I1,
     &     '' TO BE USED'')') JBF
        ENDIF
      ENDDO

!*          2.2.2.2 TOVS OBS. FILE

      DO JBF = 1 , NO6HTSL
        IF(LTOVSF(JBF)) THEN
          WRITE(NOUT,'(''    TOVS OBSERVATIONS FILE:'',I1,
     &     '' TO BE USED'')') JBF
        ENDIF
      ENDDO

!*          2.2.2.3 LEVEL-1C OBS. FILE

      DO JBF = 1 , NO6HTSL
        IF(LATOVF(JBF)) THEN
          WRITE(NOUT,'(''    LEVEL-1C OBSERVATIONS FILE:'',I1,
     &     '' TO BE USED'')') JBF
        ENDIF
      ENDDO

!*          2.2.2.4 SCAT OBS. FILE

      DO JBF = 1 , NO6HTSL
        IF(LSCATF(JBF)) THEN
          WRITE(NOUT,'(''    SCATTEROMETER OBSERVATIONS FILE:'',I1,
     &     '' TO BE USED'')') JBF
        ENDIF
      ENDDO

!*          2.2.2.5 SSMI/TRMM OBS. FILE

      DO JBF = 1 , NO6HTSL
        IF(LSSMIF(JBF)) THEN
          WRITE(NOUT,'(''   SSMI/TRMM OBSERVATIONS FILE:'',I1,
     &     '' TO BE USED'')') JBF
        ENDIF
      ENDDO

!*          2.2.2.6 GEOS OBS. FILE

      DO JBF = 1 , NO6HTSL
        IF(LGEOSF(JBF)) THEN
          WRITE(NOUT,'(''   GEOS OBSERVATIONS FILE:'',I1,
     &     '' TO BE USED'')') JBF
        ENDIF
      ENDDO

!*          2.2.2.7 AUX. OBS. FILE

      DO JBF = 1 , NO6HTSL
        IF(LAUXBF(JBF)) THEN
          WRITE(NOUT,'(''    AUX. OBSERVATIONS FILE:'',I1,
     &     '' TO BE USED'')') JBF
        ENDIF
      ENDDO

!*          2.2.2.8 SIMULATED OBS. FILE

      DO JBF = 1 , NO6HTSL
        IF(LSIMULF(JBF)) THEN
          WRITE(NOUT,'(''    SIMULATED OBSERVATIONS FILE'',I1,
     &     '' TO BE USED'')') JBF
        ENDIF
      ENDDO

!*          2.2.2.9 OLD CMA OBS. FILE

      IF(LOCMAF ) THEN
        WRITE(NOUT,'(''    OLD CMA FILE'',
     &   '' TO BE USED'')')
      ENDIF

!*          2.3   OUTPUT  OBS. FILES

      WRITE(NOUT,'(''0OBSERVATIONS OUTPUT:'')')

!*          2.3.1 NO. OF TIME SLOTS

      WRITE(NOUT,'(''    NO. OF OUTPUT TIME SLOTS:'',I5)') NOTSL
      WRITE(NOUT,'(''    NO. OF OUTPUT CMA FILES :'',I5)') NOCMA
      WRITE(NOUT,'(''    NO. OF OUTPUT BUFR FILES:'',I5)') NOBF

!*          2.4   OBSERVATION SELECTION


!*          2.4.1 OBS./CODE TYPE SELECTION

      WRITE(NOUT,'(''0FOLLOWING OBS./CODE TYPES NOT TO'',
     &             '' BE EXTRACTED'')')
      IF(.NOT.LSYNOP)        THEN
        WRITE(NOUT,'('' SYNOP '')')
      ENDIF
      IF(.NOT.LAIREP)        THEN
        WRITE(NOUT,'('' AIREP '')')
      ENDIF
      IF(.NOT.LSATOB)        THEN
        WRITE(NOUT,'('' SATOB '')')
      ENDIF
      IF(.NOT.LODRIBU)        THEN
        WRITE(NOUT,'('' DRIBU '')')
      ENDIF
      IF(.NOT.LTEMP )        THEN
        WRITE(NOUT,'('' TEMP '')')
      ENDIF
      IF(.NOT.LOPILOT)        THEN
        WRITE(NOUT,'('' PILOT '')')
      ENDIF
      IF(.NOT.LSATEM)        THEN
        WRITE(NOUT,'('' SATEM '')')
      ENDIF
      IF(.NOT.LOPAOB )        THEN
        WRITE(NOUT,'('' PAOB '')')
      ENDIF
      IF(.NOT.LSCATT)        THEN
        WRITE(NOUT,'('' SCATT '')')
      ENDIF
      IF(.NOT.LRARAD)        THEN
        WRITE(NOUT,'('' RAW RADIANCE '')')
      ENDIF
      IF(.NOT.LCD011)             THEN
        WRITE(NOUT,'('' SYNOP CODE TYPE 11 '')')
      ENDIF  
      IF(.NOT.LCD014)             THEN
        WRITE(NOUT,'('' SYNOP CODE TYPE 14 '')')
      ENDIF  
      IF(.NOT.LCD021)             THEN
        WRITE(NOUT,'('' SYNOP CODE TYPE 21 '')')
      ENDIF
      IF(.NOT.LCD022)             THEN
        WRITE(NOUT,'('' SYNOP CODE TYPE 22 '')')
      ENDIF
      IF(.NOT.LCD023)             THEN
        WRITE(NOUT,'('' SYNOP CODE TYPE 23 '')')
      ENDIF
      IF(.NOT.LCD024)             THEN
        WRITE(NOUT,'('' SYNOP CODE TYPE 24 '')')
      ENDIF
      IF(.NOT.LCD041)             THEN
        WRITE(NOUT,'('' AIREP CODE TYPE 41 '')')
      ENDIF
      IF(.NOT.LCD141)             THEN
        WRITE(NOUT,'('' AIREP CODE TYPE 141 '')')
      ENDIF
      IF(.NOT.LCD144)             THEN
        WRITE(NOUT,'('' AIREP CODE TYPE 144 '')')
      ENDIF
      IF(.NOT.LCD145)             THEN
        WRITE(NOUT,'('' AIREP CODE TYPE 145 '')')
      ENDIF
      IF(.NOT.LCD241)             THEN
        WRITE(NOUT,'('' AIREP CODE TYPE 241 '')')
      ENDIF
      IF(.NOT.LCD142)             THEN
        WRITE(NOUT,'('' AIREP CODE TYPE 142 '')')
      ENDIF
      IF(.NOT.LCD088)             THEN
        WRITE(NOUT,'('' SATOB CODE TYPE 88 '')')
      ENDIF
      IF(.NOT.LCD188)             THEN
        WRITE(NOUT,'('' SATOB CODE TYPE 188 '')')
      ENDIF
      IF(.NOT.LCD063)             THEN
        WRITE(NOUT,'('' DRIBU CODE TYPE 63 '')')
      ENDIF
      IF(.NOT.LCD064)             THEN
        WRITE(NOUT,'('' DRIBU CODE TYPE 64 '')')
      ENDIF
      IF(.NOT.LCD165)             THEN
        WRITE(NOUT,'('' DRIBU CODE TYPE 165 '')')
      ENDIF
      IF(.NOT.LCD160)             THEN
        WRITE(NOUT,'('' DRIBU CODE TYPE 160 '')')
      ENDIF
      IF(.NOT.LCD035)             THEN
        WRITE(NOUT,'('' TEMP CODE TYPE 35 '')')
      ENDIF
      IF(.NOT.LCD036)             THEN
        WRITE(NOUT,'('' TEMP CODE TYPE 36 '')')
      ENDIF
      IF(.NOT.LCD037)             THEN
        WRITE(NOUT,'('' TEMP CODE TYPE 37 '')')
      ENDIF
      IF(.NOT.LCD135)             THEN
        WRITE(NOUT,'('' TEMP CODE TYPE 135 '')')
      ENDIF
      IF(.NOT.LCD039)             THEN
        WRITE(NOUT,'('' TEMP CODE TYPE 39 '')')
      ENDIF
      IF(.NOT.LCD040)             THEN
        WRITE(NOUT,'('' TEMP CODE TYPE 40 '')')
      ENDIF
      IF(.NOT.LCD137)             THEN
        WRITE(NOUT,'('' TEMP CODE TYPE 137'')')
      ENDIF
      IF(.NOT.LCD032)             THEN
        WRITE(NOUT,'('' PILOT CODE TYPE 32 '')')
      ENDIF
      IF(.NOT.LCD033)             THEN
        WRITE(NOUT,'('' PILOT CODE TYPE 33 '')')
      ENDIF
      IF(.NOT.LCD034)             THEN
        WRITE(NOUT,'('' PILOT CODE TYPE 34 '')')
      ENDIF
      IF(.NOT.LCD086)             THEN
        WRITE(NOUT,'('' SATEM CODE TYPE 86 '')')
      ENDIF
      IF(.NOT.LCD186)             THEN
        WRITE(NOUT,'('' SATEM CODE TYPE 186 '')')
      ENDIF
      IF(.NOT.LCD185)             THEN
        WRITE(NOUT,'('' SATEM CODE TYPE 185 '')')
      ENDIF
      IF(.NOT.LCD184)             THEN
        WRITE(NOUT,'('' SATEM CODE TYPE 184 '')')
      ENDIF
      IF(.NOT.LCD200)             THEN
        WRITE(NOUT,'('' SATEM CODE TYPE 200 '')')
      ENDIF
      IF(.NOT.LCD201)             THEN
        WRITE(NOUT,'('' SATEM CODE TYPE 201 '')')
      ENDIF
      IF(.NOT.LCD202)             THEN
        WRITE(NOUT,'('' SATEM CODE TYPE 202 '')')
      ENDIF
      IF(.NOT.LCD210)             THEN
        WRITE(NOUT,'('' SATEM CODE TYPE 210 '')')
      ENDIF
      IF(.NOT.LCD211)             THEN
        WRITE(NOUT,'('' SATEM CODE TYPE 211 '')')
      ENDIF
      IF(.NOT.LCD212)             THEN
        WRITE(NOUT,'('' SATEM CODE TYPE 212 '')')
      ENDIF
      IF(.NOT.LCD215)             THEN
        WRITE(NOUT,'('' SATEM CODE TYPE 215 '')')
      ENDIF
      IF(.NOT.LCD180)             THEN
        WRITE(NOUT,'('' PAOB CODE TYPE 180'')')
      ENDIF
      IF(.NOT.LCD008)             THEN
        WRITE(NOUT,'('' SCAT. CODE TYPE 8 '')')
      ENDIF
      IF(.NOT.LCD122)             THEN
        WRITE(NOUT,'('' SCAT. CODE TYPE 122 '')')
      ENDIF
      IF(.NOT.LCD210SC)           THEN
        WRITE(NOUT,'('' SCAT. CODE TYPE 210 '')')
      ENDIF
      IF(.NOT.LCD001)             THEN
        WRITE(NOUT,'('' R. RADIANCE CODE TYPE 1 '')')
      ENDIF

!*          2.4.2 OBS. EXTRACTION AREA

      WRITE(NOUT,'(''0OBSERVATION EXTRACTION AREA:'')')
      WRITE(NOUT,'('' NORTH:'',F10.4)') OBNLAT
      WRITE(NOUT,'('' SOUTH:'',F10.4)') OBSLAT
      WRITE(NOUT,'('' WEST: '',F10.4)') OBWLON
      WRITE(NOUT,'('' EAST: '',F10.4)') OBELON

!*          2.4.3 OBS. EXCLUSION AREA

      WRITE(NOUT,'(''0OBSERVATION EXCLUSION AREA:'')')
      WRITE(NOUT,'('' NORTH:'',F10.4)') EXNLAT
      WRITE(NOUT,'('' SOUTH:'',F10.4)') EXSLAT
      WRITE(NOUT,'('' WEST: '',F10.4)') EXWLON
      WRITE(NOUT,'('' EAST: '',F10.4)') EXELON

!*          2.4.4 OBS. DIAGNOSTICS

      IF(LOPRBUFR)          THEN
        WRITE(NOUT,'(''0PRINT OF BUFR REPORTS REQUESTED'')')
      ENDIF
      IF(LOPRCMD)          THEN
        WRITE(NOUT,'(''0PRINT OF CMA DDRS REQUESTED'')')
      ENDIF
      IF(LOPRCMA)          THEN
        WRITE(NOUT,'(''0PRINT OF CMA REPORTS REQUESTED'')')
      ENDIF
      IF(LOPRBUFR.OR.LOPRCMA)          THEN
        WRITE(NOUT,'('' PRINT OBS./CODE TYPE:'',I5)') NOCTRQ
        WRITE(NOUT,'('' PRINT AREA:'')')
        WRITE(NOUT,'('' N. LAT.:'',F10.2)') RDINLAT
        WRITE(NOUT,'('' S. LAT.:'',F10.2)') RDISLAT
        WRITE(NOUT,'('' W. LON.:'',F10.2)') RDIWLON
        WRITE(NOUT,'('' E. LON.:'',F10.2)') RDIELON
      ENDIF

!*          2.4.5 OBS. TO BE SKIPPED

      IC = 0
 2451 CONTINUE
      IC = IC +1
      IF(IC.GT.JPMXSRLL)                           GO TO 246
      IF(NSKIPBR(IC).NE.0)         THEN
        WRITE(NOUT,'(''0BUFR REPORT NO.: '',I10,
     &   '' TO BE SKIPPED'')')       NSKIPBR(IC)
        GO TO 2451
      ENDIF

!*          2.4.6 OBS. RANGE TO BE WRITTEN OUT

 246  CONTINUE
      IF(NBURAN1.NE.0.AND.
     &   NBURAN2.NE.0     )         THEN
        WRITE(NOUT,'(''0BUFR REPORT(S) FROM: '',I10,'' TO '',I10,
     &   '' TO BE WRITTEN OUT FOR DEBUGGING'')')
     &   NBURAN1,NBURAN2
      ENDIF

!*          2.5   TIME SLOT PARAMETERS

      WRITE(NOUT,'(''0CENTRAL DAY AND HOUR:'',2I4)')
     &                NCENDA , NCENHO
      WRITE(NOUT,'('' TIME SLOT USED :'',I4,'' HOURS'')') NTIMSL
      WRITE(NOUT,'('' NUMBER OF TIME SLOTS :'',I4)')      NOTSL
      WRITE(NOUT,'('' NUMBER OF CMA FILES :'',I4)')       NOCMA

!*          2.6   PERSISTENCE ERROR/PRESSURE TENDENCY CORRECTION

      IF(LERRPERS)        THEN
        WRITE(NOUT,'(''0PERSISTENCE ERROR TO BE ASSIGNED'')')
      ENDIF
      IF(LBIASCV )        THEN
        WRITE(NOUT,'(''0BIAS CORRECTED VALUES TO BE USED FOR:'')')
        IF(LTBIASC)         THEN
          WRITE(NOUT,'(''     TEMPERATURE'')')
        ENDIF
        IF(LHBIASC)         THEN
          WRITE(NOUT,'(''     HUMIDITY'')')
        ENDIF
      ENDIF
      IF(LBIASCVO)        THEN
        WRITE(NOUT,'(''0BIAS CORRECTED VALUES (OLD STYLE)'',
     &               '' TO BE USED'')')
      ENDIF
      IF(LTENDCOR)        THEN
        WRITE(NOUT,'(''0PRESSURE TENDENCY CORRECTION TO BE APPLIED'')')
      ENDIF

!*          2.7   FEEDBACK INITIALISATION

      IF(LIFDBACK)        THEN
        WRITE(NOUT,'(''0FEEDBACK INITIALISATION TO BE CARRIED OUT'')')
      ENDIF

!*          2.8   BUFR FORMAT CHECKING

      IF(LBUFRFC)         THEN
        WRITE(NOUT,'(''0BUFR FORMAT CHECKING IS ON'')')
        IF(LBFCFAIL)         THEN
           WRITE(NOUT,'('' WITH FAIL SWITCH ON'')')
        ELSE
           WRITE(NOUT,'('' WITH FAIL SWITCH OFF'')')
        ENDIF
      ELSE
        WRITE(NOUT,'(''0BUFR FORMAT CHECKING IS OFF'')')
      ENDIF

!*          2.9   BUFR SOFTWARE SWITCHES

      IF(LBIGVALU)         THEN
        WRITE(NOUT,'(''0BIG VALUES TO BE PACKED AS NON-MISSING'',
     &   '' IND.'')')
      ELSE
        WRITE(NOUT,'(''0BIG VALUES TO BE PACKED AS MISSING'',
     &   '' IND.'')')
      ENDIF

      IF(LBIGVALUE)        THEN
        WRITE(NOUT,'(''0EXTRA BIG VALUES TO BE PACKED AS'',
     &   '' NON-MISSING IND.'')')
      ENDIF

      IF(LSPEEDUP)         THEN
        WRITE(NOUT,'(''0BUFR SOFTWARE SPEEDUP OPTION IS ON'')')
      ELSE
        WRITE(NOUT,'(''0BUFR SOFTWARE SPEEDUP OPTION IS OFF'')')
      ENDIF

      IF(LBSSPLIT)         THEN
        WRITE(NOUT,'(''0BUFR SOFTWARE MULTI SUBSET SPLIT IS ON'')')
      ELSE
        WRITE(NOUT,'(''0BUFR SOFTWARE MULTI SUBSET SPLIT IS OFF'')')
      ENDIF

      IF(LBSCOMPR)         THEN
        WRITE(NOUT,'(''0BUFR SOFTWARE MULTI SUBSET COMPRESS IS ON'')')
      ELSE
        WRITE(NOUT,'(''0BUFR SOFTWARE MULTI SUBSET COMPRESS IS OFF'')')
      ENDIF

      IF(LHATBUEN)         THEN
        WRITE(NOUT,'(''0HAT BUFR ENCODER IS ON'')')
      ELSE
        WRITE(NOUT,'(''0BUFR LIB ENCODER IS ON'')')
      ENDIF

!*          2.10  BUFR OBS. PREPARATION

      IF(LBOPRPRO)        THEN
        WRITE(NOUT,'(''0INPUT BUFR OBS. PRIOR PREPARATION IS ON'')')
      ELSE
        WRITE(NOUT,'(''0INPUT BUFR OBS. PRIOR PREPARATION IS OFF'')')
      ENDIF

!*          2.11  SCAT. RELATED INFO. (INTERFACE, THINNING ETC.)

      IF(LSCATINT)        THEN
        WRITE(NOUT,'(''0SCAT. INTERFACE TO BE USED'')')
        IF(LSINOSOL)        THEN
          WRITE(NOUT,'('' SCAT. INTERFACE NO SOLUTION CASE'',
     &     '' DIAGNOSTICS IS ON'')')
        ELSE
          WRITE(NOUT,'('' SCAT. INTERFACE NO SOLUTION CASE'',
     &     '' DIAGNOSTICS IS OFF'')')
        ENDIF
      ENDIF

      IF(LSCATTHI)        THEN
        WRITE(NOUT,'(''0SCAT. THINNING IS ON'')')
        WRITE(NOUT,'('' SCAT. THINNING FACTOR:'',I10)') NTHINSCA
        IF(LTOTSCTH)       THEN
          WRITE(NOUT,'('' ONLY THINNED SCAT. DATA ARE PASSED ON'')')
        ENDIF
      ENDIF

!*          2.12  THICKNESS/PWC LAYERS

      IF(LOBTHLAY)        THEN
        WRITE(NOUT,'(''0THICKNESS EXTRACTION FOR OBSERVED'',
     &   '' PREESSURE LAYERS'')')
        WRITE(NOUT,'('' NO. OF THICKNESS LAYERS: '',I10)') NOTHLAY
      ELSE
        WRITE(NOUT,'(''0THICKNESS EXTRACTION FOR PREDFINED'',
     &   '' PREESSURE LAYERS'')')
        WRITE(NOUT,'('' NO. OF THICKNESS LAYERS: '',I10)') NOTHLAY
        WRITE(NOUT,'('' THICKNESS LAYERS: '')')
        DO JLAY = 1 , NOTHLAY
          WRITE(NOUT,'('' BOTTOM PRESSURE:'',F10.2,
     &     '' TOP PRESSURE:'',F10.2)')
     &     BTHLAY(JLAY),TTHLAY(JLAY)
        ENDDO
      ENDIF
      IF(LERRTHI)         THEN
        WRITE(NOUT,'(''0THICKNESS OBS. ERRORS TO BE ASSIGNED'')')
      ELSE
        WRITE(NOUT,'(''0THICKNESS OBS. ERRORS NOT TO BE ASSIGNED'')')
      ENDIF
      IF(LOBPWLAY)        THEN
        WRITE(NOUT,'(''0PWC EXTRACTION FOR OBSERVED'',
     &   '' PREESSURE LAYERS'')')
        WRITE(NOUT,'('' NO. OF PWC LAYERS: '',I10)') NOPWLAY
      ELSE
        WRITE(NOUT,'(''0PWC EXTRACTION FOR PREDFINED'',
     &   '' PREESSURE LAYERS'')')
        WRITE(NOUT,'('' NO. OF PWC LAYERS: '',I10)') NOPWLAY
        WRITE(NOUT,'('' PWC LAYERS: '')')
        DO JLAY = 1 , NOPWLAY
          WRITE(NOUT,'('' BOTTOM PRESSURE:'',F10.2,
     &     '' TOP PRESSURE:'',F10.2)')
     &     BPWLAY(JLAY),TPWLAY(JLAY)
        ENDDO
      ENDIF
      IF(LERRPWC)         THEN
        WRITE(NOUT,'(''0PWC OBS. ERRORS TO BE ASSIGNED'')')
      ELSE
        WRITE(NOUT,'(''0PWC OBS. ERRORS NOT TO BE ASSIGNED'')')
      ENDIF
      IF(LRHERRMO)        THEN
        WRITE(NOUT,'(''0REL. HUM. OBS. ERRORS TO BE MODELLED'')')
      ELSE
        WRITE(NOUT,'(''0REL. HUM. OBS. ERRORS TO BE ASSIGNED'')')
      ENDIF
      IF(LPERERCO)        THEN
        WRITE(NOUT,'(''0PERSISTENCE ERRORS ARE EVALUTED USING'',
     &   '' ROUTINES COMMON WITH IFS'')')
      ELSE
        WRITE(NOUT,'(''0PERSISTENCE ERRORS ARE EVALUTED USING'',
     &   '' LOCAL ROUTINES'')')
      ENDIF
      IF(LFINERCO)        THEN
        WRITE(NOUT,'(''0FINAL OBS. ERRORS ARE EVALUTED USING'',
     &   '' ROUTINES COMMON WITH IFS'')')
      ELSE
        WRITE(NOUT,'(''0FINAL OBS. ERRORS ARE EVALUTED USING'',
     &   '' LOCAL ROUTINES'')')
      ENDIF

!*          2.13  SSMI RELATED INFO. (INTERFACE, THINNING ETC.)

      IF(LSSMITHI)        THEN
        WRITE(NOUT,'(''0SSMI THINNING IS ON'')')
        WRITE(NOUT,'('' SSMI THINNING FACTOR:'',I10)') NSSMISKI
      ENDIF

!*          2.14  IFS COMMUNICATION FILE CREATION

      IF(LIFSCOMM)        THEN
        WRITE(NOUT,'(''0IFS COMMUNICATION FILE TO BE CARRIED OUT'')')
      ENDIF

!*          2.15  NO. OF CMA (SORTED) TIME SLOTS

      WRITE(NOUT,'(''0NO OF SORTED CMA TIME SLOTS'',I10)') NOSORTSL

!*          2.16  NO. AND LIST OF ACCEPTABLE BUFR EDITIONS

      WRITE(NOUT,'('' NO. OF ACCEPTABLE BUFR EDITIONS :'',I10)')
     &                NPBUFRE
      WRITE(NOUT,'('' LIST OF ACCEPTABLE BUFR EDITIONS:'',I10)')
     &                NBUFRED(  1)
      DO JBE = 2 , NPBUFRE
        WRITE(NOUT,'(''                                  '',I10)')
     &   NBUFRED(JBE)
      ENDDO

!*          2.17  CHANGE OF CENTURY LIMIT

      WRITE(NOUT,'(''0YEAR LIMIT TO CHANGE CENTURY: '',I10)') NCENYEAL

      WRITE(NOUT,'(''0'')')
!*
!-----------------------------------------------------------------------

!        3.       RETURN
!                 ------

      RETURN
      END SUBROUTINE PRAMBMKC
