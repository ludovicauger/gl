      SUBROUTINE PRAMBBFB

!**** SUBROUTINE PRAMBBFB - PRINT THE PREAMBLE FOR BUFR FEEDBACK

!        D. VASILJEVIC   ECMWF     28/9/94

!     PURPOSE
!     -------

!        PRINT THE PREAMBLE TO THE DATA ASSIMILATION
!     PRE-PROCESSING BUFR FEEDBACK RUN

!**   INTERFACE
!     ---------


!        PRAMBBFB IS CALLED FROM PREAMB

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



      USE YOMCMA   , ONLY : NDEPLISL ,NDEPLIST ,NODEPT   ,NRESUPD  ,
     &            NUSDUPD  ,NOSIMUL  ,NO1DVLV  ,NO1DVVA  ,NO1DVSLV ,
     &            NO1DVLVA ,NO1DVVAA ,NO1DVSLVA,NO1DVLVS ,NO1DVVAS ,
     &            NO1DSLVS ,LMODPRF  ,LMPSYNOP ,LMPAIREP ,LMPSATOB ,
     &            LMPDRIBU ,LMPTEMP  ,LMPPILOT ,LMPSATEM ,LMPPAOB  ,
     &            LMPSCAT  ,LMPRRAWR ,LTOVSOH  ,LTOPASS  ,LTO1DVA  ,
     &            LTO1DSL  ,LTO1DUL  ,LTOBICO  ,LSSMIOH  ,LSSPASS  ,
     &            LSS1DVA  ,LSS1DSL  ,LSS1DUL  ,LATOVOH  ,LATPASS  ,
     &            LAT1DVA  ,LAT1DSL  ,LAT1DUL  ,LATBICO
      USE COMBUFR  , ONLY : NBUFRED  ,NPBUFRE  ,LFDBBF   ,LBUFRFC  ,
     &            LBSSPLIT ,LBSCOMPR ,LHATBUEN ,LBFCFAIL ,LBIGVALU ,
     &            LBIGVALUE,LSPEEDUP ,
     &            NMXBSTN  ,NBUFCELM ,NBUFCPKT ,NBUFCPFM
      USE YOMLVLY  , ONLY : LOBTHLAY ,LOBPWLAY ,NOTHLAY  ,NOPWLAY  ,
     &            TTHLAY   ,BTHLAY   ,TPWLAY   ,BPWLAY
      USE YOMGLP   , ONLY : L3DVAR   ,LINCREM  ,LSYNOP   ,LCD011   ,
     &            LCD014   ,LCD021   ,LCD022   ,LCD023   ,LCD024   ,
     &            LAIREP   ,LCD041   ,LCD141   ,LCD142   ,LCD144   ,
     &            LCD145   ,LCD241   ,LSATOB   ,LCD088   ,LCD188   ,
     &            LODRIBU  ,LCD063   ,LCD064   ,LCD165   ,LCD160   ,
     &            LTEMP    ,LCD035   ,LCD036   ,LCD037   ,LCD135   ,
     &            LCD137   ,LCD039   ,LCD040   ,LOPILOT  ,LCD032   ,
     &            LCD033   ,LCD034   ,LSATEM   ,LCD086   ,LCD186   ,
     &            LCD185   ,LCD184   ,LCD200   ,LCD201   ,LCD202   ,
     &            LCD210   ,LCD211   ,LCD212   ,LCD215   ,LOPAOB   ,
     &            LCD180   ,LSCATT   ,LCD008   ,LCD122   ,LCD210SC ,
     &            LRARAD   ,LCD001   ,NANDAT   ,NANTIM   ,NOTSL    ,
     &            NOCMA    ,NTIMSL   ,NCENDA   ,NCENHO   ,OBNLAT   ,
     &            OBSLAT   ,OBWLON   ,OBELON   ,EXNLAT   ,EXSLAT   ,
     &            EXWLON   ,EXELON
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
      USE PARDIA   , ONLY : JPMXSRLL
      USE COMDIA   , ONLY : LOPRCMA  ,LOPRCMD  ,LOPRBUFR ,RDINLAT  ,
     &            RDISLAT  ,RDIWLON  ,RDIELON  ,NOCTRQ   ,NBURAN1  ,
     &            NBURAN2  ,NSKIPBR
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
!*
!-----------------------------------------------------------------------

!        1.       PRESET
!                 ------

!*
!-----------------------------------------------------------------------

!        2.       BUFR FEEDBACK PREAMBLE
!                 ----------------------


!*          2.1   VARIATIONAL ANALYSIS TYPE OF BUFR FEEDBACK


!*          2.1.1 3D/4D RUN

      IF(L3DVAR)         THEN
        WRITE(NOUT,'(''03D VARIATIONAL ANALYSIS'',
     &   '' BUFR FEEDBACK RUN'')')
      ELSE
        WRITE(NOUT,'(''04D VARIATIONAL ANALYSIS'',
     &   '' BUFR FEEDBACK RUN'')')
      ENDIF
      WRITE(NOUT,'(''0ANALYSIS DATE: '',I10)') NANDAT
      WRITE(NOUT,'('' ANALYSIS TIME: '',I10)') NANTIM

!*          2.1.2 NO. OF SIMULATIONS

      WRITE(NOUT,'('' NO. OF SIMULATIONS DONE:'',I5)') NOSIMUL

!*          2.1.3 INCREMENTAL RUN

      IF(LINCREM)        THEN
        WRITE(NOUT,'(''0INCREMENTAL APPROACH'')')
        WRITE(NOUT,'('' WITH NO. OF PLANNED/USED UPDATES:'',2(I5,1X))')
     &   NRESUPD,NUSDUPD
      ENDIF

!*          2.1.4 ADDITIONAL DEPARTURES

      WRITE(NOUT,'(''0NO. ADDITIONAL DEPARTURES AVAILABLE:'',I5)')
     &                   NODEPT
      IF(NODEPT.GT.0)    THEN
        WRITE(NOUT,'('' LIST OF SIMULATIONS FOR WHICH DEPARTURES'',
     &   '' ARE SAVED'')')
        DO JDEP = 0,NDEPLISL
          IF(JDEP.LT.NOSIMUL)          THEN
            IF(NDEPLIST(JDEP).EQ.1)      THEN
              WRITE(NOUT,'('' SIMULATION NO.:'',I5)') JDEP
            ENDIF
          ENDIF
        ENDDO
      ENDIF

!*          2.1.5 MULTIPLE/SINGLE FILE(S)

      IF(NOCMA.GT.1)    THEN
        WRITE(NOUT,'('' WITH MULTIPLE CMA FILES'')')
      ELSE
        WRITE(NOUT,'('' WITH SINGLE CMA FILE'')')
      ENDIF

!*          2.1.6 NO. OF 1D VAR RETRIEVED LEVELS

      WRITE(NOUT,'(''0NO. OF 1D VAR (TOVS) RETRIEVED LEVELS :''
     &,               I5)') NO1DVLV
      WRITE(NOUT,'(''0NO. OF 1D VAR (LEVEL-1C) RETRIEVED LEVELS:''
     &,               I5)') NO1DVLVA
      WRITE(NOUT,'(''0NO. OF 1D VAR (SSMI/TRMM) RETRIEVED LEVELS :''
     &,               I5)') NO1DVLVS

!*          2.1.7 NO. OF 1D VAR UPPERAIR RETRIEVED VARIABLES

      WRITE(NOUT,'(''0NO. OF 1D VAR (TOVS) UPPERAIR RETRIEVED''
     &,            '' VAR. :'',I5)') NO1DVVA
      WRITE(NOUT,'(''0NO. OF 1D VAR (LEVEL-1C) UPPERAIR RETRIEVED''
     &,            '' VAR.:'',I5)')  NO1DVVAA
      WRITE(NOUT,'(''0NO. OF 1D VAR (SSMI/TRMM) UPPERAIR RETRIEVED''
     &,            '' VAR. :'',I5)') NO1DVVAS

!*          2.1.8 NO. OF 1D VAR SINGLE LEVEL RETRIEVED VARIABLES

      WRITE(NOUT,'(''0NO. OF 1D VAR (TOVS) SINGLE LEVEL RETRIEVED''
     &,            '' VAR. :'',I5)') NO1DVSLV
      WRITE(NOUT,'(''0NO. OF 1D VAR (LEVEL-1C) SINGLE LEVEL RETRIEVED''
     &,            '' VAR.:'',I5)')  NO1DVSLVA
      WRITE(NOUT,'(''0NO. OF 1D VAR (SSMI/TRMM) SINGLE LEVEL RETRIEVED''
     &,            '' VAR. :'',I5)') NO1DSLVS

!*          2.1.9 MODEL PROFILE

      IF(LMODPRF)          THEN
        WRITE(NOUT,'(''0MODEL PROFILES AT OBS. POINTS PRESENT FOR:'')')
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
      ELSE
        WRITE(NOUT,'(''0MODEL PROFILES AT OBS. POINTS NOT PRESENT'')')
      ENDIF

!*          2.1.10 TOVS/SSMI/TRMM/LEVEL-1C EXTENDED OPTIONAL HEADER

      IF(LTOVSOH)          THEN
        WRITE(NOUT,'(''0EXTENDED TOVS OPTIONAL HEADER PRESENT'',
     &   '' WITH:   '')')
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
        WRITE(NOUT,'(''0EXTENDED TOVS OPTIONAL HEADER NOT PRESENT'')')
      ENDIF
      IF(LSSMIOH)          THEN
        WRITE(NOUT,'(''0EXTENDED SSMI/TRMM OPTIONAL HEADER PRESENT'',
     &   '' WITH:   '')')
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
        WRITE(NOUT,'(''0EXTENDED SSMI/TRMM OPTIONAL HEADER NOT'',
     &               '' PRESENT'')')
      ENDIF
      IF(LATOVOH)          THEN
        WRITE(NOUT,'(''0EXTENDED LEVEL-1C OPTIONAL HEADER PRESENT'',
     &   '' WITH:   '')')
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
        WRITE(NOUT,'(''0EXTENDED LEVEL-1C OPT HEAD NOT PRESENT'')')
      ENDIF

!*          2.2   INPUT OBS. FILES

      WRITE(NOUT,'(''0   BUFR OBSERVATION INPUT:'')')

!*          2.2.1 TEMPORARY BUFR FEEDBACK FILE

      IF(LFDBBF)     THEN
        WRITE(NOUT,'(''                           - TEMPORARY'',
     &   '' BUFR FILE CREATED BY MAKE CMA'')')
      ELSE
        WRITE(NOUT,'(''                           - NONE'')')
      ENDIF

!*          2.3   OBSERVATION SELECTION


!*          2.3.1 OBS./CODE TYPE SELECTION

      WRITE(NOUT,'(''0FOLLOWING OBS./CODE TYPES NOT TO'',
     &             '' BE FEDBACK'')')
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

!*          2.3.2 OBS. EXTRACTION AREA

      WRITE(NOUT,'(''0OBSERVATION EXTRACTION AREA:'')')
      WRITE(NOUT,'('' NORTH:'',F10.4)') OBNLAT
      WRITE(NOUT,'('' SOUTH:'',F10.4)') OBSLAT
      WRITE(NOUT,'('' WEST: '',F10.4)') OBWLON
      WRITE(NOUT,'('' EAST: '',F10.4)') OBELON

!*          2.3.3 OBS. EXCLUSION AREA

      WRITE(NOUT,'(''0OBSERVATION EXCLUSION AREA:'')')
      WRITE(NOUT,'('' NORTH:'',F10.4)') EXNLAT
      WRITE(NOUT,'('' SOUTH:'',F10.4)') EXSLAT
      WRITE(NOUT,'('' WEST: '',F10.4)') EXWLON
      WRITE(NOUT,'('' EAST: '',F10.4)') EXELON

!*          2.3.4 OBS. DIAGNOSTICS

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

!*          2.3.5 OBS. TO BE SKIPPED

      IC = 0
 2351 CONTINUE
      IC = IC +1
      IF(IC.GT.JPMXSRLL)                           GO TO 236
      IF(NSKIPBR(IC).NE.0)         THEN
        WRITE(NOUT,'(''0CMA/BUFR REPORT NO.: '',I10,
     &   '' TO BE SKIPPED'')')       NSKIPBR(IC)
        GO TO 2351
      ENDIF

!*          2.3.6 OBS. RANGE TO BE WRITTEN OUT

 236  CONTINUE
      IF(NBURAN1.NE.0.AND.
     &   NBURAN2.NE.0     )         THEN
        WRITE(NOUT,'(''0BUFR REPORT(S) FROM: '',I10,'' TO '',I10,
     &   '' TO BE WRITTEN OUT FOR DEBUGGING'')')
     &   NBURAN1,NBURAN2
      ENDIF

!*          2.4   TIME SLOT PARAMETERS

      WRITE(NOUT,'(''0CENTRAL DAY AND HOUR:'',2I4)')
     &                NCENDA , NCENHO
      WRITE(NOUT,'('' TIME SLOT USED :'',I4,'' HOURS'')') NTIMSL
      WRITE(NOUT,'('' NUMBER OF TIME SLOTS :'',I4)')      NOTSL
      WRITE(NOUT,'('' NUMBER OF CMA FILES :'',I4)')       NOCMA

!*          2.7   BUFR FORMAT CHECKING, BIG VALUE PACKING,
!                 SPEEDUP ETC.

      IF(LBUFRFC)        THEN
        WRITE(NOUT,'(''0BUFR FORMAT CHECKING IS ON'')')
        IF(LBFCFAIL)        THEN
           WRITE(NOUT,'('' WITH FAIL SWITCH ON'')')
        ELSE
           WRITE(NOUT,'('' WITH FAIL SWITCH OFF'')')
        ENDIF
      ELSE
        WRITE(NOUT,'(''0BUFR FORMAT CHECKING IS OFF'')')
      ENDIF

      IF(LBIGVALU)         THEN
        WRITE(NOUT,'(''0BIG VALUES TO BE PACKED AS NON-MISSING'',
     &   '' IND.'')')
      ELSE
        WRITE(NOUT,'(''0BIG VALUES TO BE PACKED AS MISSING'',
     &   '' IND.'')')
      ENDIF

      IF(LBIGVALUE)         THEN
        WRITE(NOUT,'(''0EXTRA BIG VALUES TO BE PACKED AS'',
     &               '' NON-MISSING IND.'')')
      ENDIF

      IF(LSPEEDUP)         THEN
        WRITE(NOUT,'(''0BUFR SOFTWARE SPEEDUP OPTION IS ON'')')
      ELSE
        WRITE(NOUT,'(''0BUFR SOFTWARE SPEEDUP OPTION IS OFF'')')
      ENDIF

!*          2.8   PRINT PREPARED BUFR REPORT FOR ENCODING

      IF(LFDBKPR)        THEN
        WRITE(NOUT,'(''0FEEDBACK BUFR REPORT(S) TO BE PRINTED'',
     &   '' BEFORE ENCODING'')')
      ENDIF

!*          2.9   VARIOUS FEEDBACK SWITCHES

      IF(LFBREVST)       THEN
        WRITE(NOUT,'(''0FEEDBACK OF REPORT EVENTS/STATUS:'')')
        IF(LFBREVE1)       THEN
          WRITE(NOUT,'(''    REPORT EVENTS 1'')')
        ENDIF
        IF(LFBRBLEV)       THEN
          WRITE(NOUT,'(''    REPORT BL EVENTS'')')
        ENDIF
        IF(LFBREVE2)       THEN
          WRITE(NOUT,'(''    REPORT EVENTS 2'')')
        ENDIF
        IF(LFBRSTAT)       THEN
          WRITE(NOUT,'(''    REPORT STATUS'')')
        ENDIF
      ELSE
        WRITE(NOUT,'(''0NO FEEDBACK OF REPORT EVENTS/STATUS:'')')
      ENDIF

      IF(LFBDFLAG)       THEN
        WRITE(NOUT,'(''0FEEDBACK OF DATUM FLAGS:'')')
        IF(LFBDFGFL)       THEN
          WRITE(NOUT,'(''    FEEDBACK OF DATUM FG FLAGS'')')
        ENDIF
        IF(LFBDANFL)       THEN
          WRITE(NOUT,'(''    FEEDBACK OF DATUM ANAL. FLAGS'')')
        ENDIF
        IF(LFBDBLFL)       THEN
          WRITE(NOUT,'(''    FEEDBACK OF DATUM BLACK L. FLAGS'')')
        ENDIF
        IF(LFBDDEFL)       THEN
          WRITE(NOUT,'(''    FEEDBACK OF DATUM DEPART. FLAGS'')')
        ENDIF
        IF(LFBDFIFL)       THEN
          WRITE(NOUT,'(''    FEEDBACK OF DATUM FINAL FLAGS '')')
        ENDIF
      ELSE  
        WRITE(NOUT,'(''0NO FEEDBACK OF DATUM FLAGS'')')
      ENDIF

      IF(LFBDEVST)       THEN
        WRITE(NOUT,'(''0FEEDBACK OF DATUM EVENTS:'')')
        IF(LFBDEVE1)       THEN
          WRITE(NOUT,'(''    FEEDBACK OF DATUM EVENTS 1'')')
        ENDIF
        IF(LFBDBLEV)       THEN
          WRITE(NOUT,'(''    FEEDBACK OF DATUM BLACK L. EVENTS'')')
        ENDIF
        IF(LFBDEVE2)       THEN
          WRITE(NOUT,'(''    FEEDBACK OF DATUM EVENTS 2'')')
        ENDIF
        IF(LFBDSTAT)       THEN
          WRITE(NOUT,'(''    FEEDBACK OF DATUM STATUS'')')
        ENDIF
      ELSE  
        WRITE(NOUT,'(''0NO FEEDBACK OF DATUM EVENTS'')')
      ENDIF

      IF(LFBDQCCO)       THEN
        WRITE(NOUT,'(''0FEEDBACK OF DATUM QC CONSTANTS:'')')
        IF(LNEWQCCO)       THEN
          WRITE(NOUT,'(''    NEW STYLE'')')
        ELSE
          WRITE(NOUT,'(''    OLD STYLE '')')
        ENDIF
      ELSE
        WRITE(NOUT,'(''0NO FEEDBACK OF DATUM QC CONSTANTS'')')
      ENDIF

      IF(LFBDDEPT)       THEN
        WRITE(NOUT,'(''0FEEDBACK OF DATUM DEPARTURES:'')')
        IF(LFBDFGDE)       THEN
          WRITE(NOUT,'(''   FG DEPARTURES'')')
        ENDIF
        IF(LFBDANDE)       THEN
          WRITE(NOUT,'(''   DATUM ANAL. DEP.:'')')
          IF(LINCREM)        THEN
            IF(LFBDUIDE)       THEN
              WRITE(NOUT,'(''       DATUM UPDATE'',
     &         '' INITIAL DEP.'')')
            ENDIF
            IF(LFBDUHDE)       THEN
              WRITE(NOUT,'(''       DATUM UPDATE'',
     &         '' HIGH RES. (FC1) DEP.'')')
            ENDIF
            IF(LFBDULID)       THEN
              WRITE(NOUT,'(''       DATUM UPDATE'',
     &         '' LOW RES. (FC2) DEP.'')')
            ENDIF
            IF(LFBDULFD)       THEN
              WRITE(NOUT,'(''       DATUM UPDATE'',
     &         '' FINAL LOW RES. DEP.'')')
            ENDIF
          ENDIF
          IF(LFBDSIDE)       THEN
            WRITE(NOUT,'(''          DATUM SIMULATION'',
     &       '' DEP.'')')
          ENDIF
          IF(LFBDFIDE)       THEN
            WRITE(NOUT,'(''          DATUM FINAL FINAL'',
     &       '' DEP.'')')
          ENDIF
        ENDIF
      ELSE
        WRITE(NOUT,'(''0NO FEEDBACK OF DATUM DEPARTURES'')')
      ENDIF

      IF(LFBDERRS)         THEN
        WRITE(NOUT,'(''0FEEDBACK OF DATUM ERROR STATISTICS:'')')
        IF(LFBDFIER)         THEN
          WRITE(NOUT,'(''    FINAL OBS. ERORRS'')')
        ENDIF
        IF(LFBDOBER)         THEN
          WRITE(NOUT,'(''    OBS. ERORRS'')')
        ENDIF
        IF(LFBDPEER)         THEN
          WRITE(NOUT,'(''    PERSISTENCE ERORRS'')')
        ENDIF
        IF(LFBDREER)         THEN
          WRITE(NOUT,'(''    REPRESENTATIVNESS ERORRS'')')
        ENDIF
        IF(LFBDFGER)         THEN
          WRITE(NOUT,'(''    FIRST GUESS ERORRS'')')
        ENDIF
      ELSE
        WRITE(NOUT,'(''0NO FEEDBACK OF DATUM ERROR STATISTICS'')')
      ENDIF

      IF(LEMULDEP)       THEN
        WRITE(NOUT,'(''0DEPARTURES ARE EMULATED'')')
      ELSE
        WRITE(NOUT,'(''0TRUE 0DEPARTURES ARE USED'')')
      ENDIF

      IF(LFEEDTPR)       THEN
        WRITE(NOUT,'(''0THICKNESS, PWC AND RADIANCE FEEDBACK'')')
      ENDIF

      IF(LFEEDTP )       THEN
        WRITE(NOUT,'(''0THICKNESS, PWC FEEDBACK'')')
        IF(LTHPWTOG)       THEN
          WRITE(NOUT,'(''   AND TO FEED THEM BACK TOGATHER'')')
        ELSE
          WRITE(NOUT,'(''   AND TO FEED THEM BACK ONE BY ONE'')')
        ENDIF
      ENDIF

      IF(LFEEDRA )       THEN
        WRITE(NOUT,'(''0RADIANCE FEEDBACK'')')
      ENDIF

      IF(LOBTHLAY)        THEN
        WRITE(NOUT,'(''0OBSERVED THICKNESS '',
     &   '' PRESSURE LAYERS'')')
        WRITE(NOUT,'('' NO. OF THICKNESS LAYERS: '',I10)') NOTHLAY
      ELSE
        WRITE(NOUT,'(''0PREDEFINED THICKNESS '',
     &   '' PRESSURE LAYERS'')')
        WRITE(NOUT,'('' NO. OF THICKNESS LAYERS: '',I10)') NOTHLAY
        WRITE(NOUT,'('' THICKNESS LAYERS: '')')
        DO JLAY = 1 , NOTHLAY
          WRITE(NOUT,'('' BOTTOM PRESSURE:'',F10.2,
     &     '' TOP PRESSURE:'',F10.2)')
     &     BTHLAY(JLAY),TTHLAY(JLAY)
        ENDDO
      ENDIF

      IF(LOBPWLAY)        THEN
        WRITE(NOUT,'(''0OBSERVED PWC'',
     &   '' PRESSURE LAYERS'')')
        WRITE(NOUT,'('' NO. OF PWC LAYERS: '',I10)') NOPWLAY
      ELSE
        WRITE(NOUT,'(''0PREDEFINED PWC'',
     &   '' PRESSURE LAYERS'')')
        WRITE(NOUT,'('' NO. OF PWC LAYERS: '',I10)') NOPWLAY
        WRITE(NOUT,'('' PWC LAYERS: '')')
        DO JLAY = 1 , NOPWLAY
          WRITE(NOUT,'('' BOTTOM PRESSURE:'',F10.2,
     &     '' TOP PRESSURE:'',F10.2)')
     &     BPWLAY(JLAY),TPWLAY(JLAY)
        ENDDO
      ENDIF

      IF(LPRESAFB)        THEN
        WRITE(NOUT,'(''0TOVS PRESAT FEEDBACK IS ON '')')
        IF(LNEWSTTPD)       THEN
          WRITE(NOUT,'(''0NEW STYLE PRESAT DIFFERENCES FB IS ON '')')
        ELSE
          WRITE(NOUT,'(''0NEW STYLE PRESAT DIFFERENCES FB IS OFF'')')
        ENDIF
        IF(LPRESABI)        THEN
          WRITE(NOUT,'(''0PRESAT BIAS FB IS ON '')')
        ELSE
          WRITE(NOUT,'(''0PRESAT BIAS FB IS OFF'')')
        ENDIF
        IF(LPRESASD)        THEN
          WRITE(NOUT,'(''0PRESAT SD FB IS ON '')')
        ELSE
          WRITE(NOUT,'(''0PRESAT SD FB IS OFF'')')
        ENDIF
        IF(LPRESAFG)        THEN
          WRITE(NOUT,'(''0PRESAT FG DEPARTURE FB IS ON '')')
        ELSE
          WRITE(NOUT,'(''0PRESAT FG DEPARTURE FB IS OFF'')')
        ENDIF
        IF(LTO1DVF )        THEN
          WRITE(NOUT,'(''01D VAR RELATED PARAM. FB IS ON '')')
        ELSE
          WRITE(NOUT,'(''01D VAR RELATED PARAM. FB IS OFF'')')
        ENDIF
        IF(LTO1DSF )        THEN
          WRITE(NOUT,'(''01D VAR SINGLE LEVEL PARAM. FB IS ON '')')
        ELSE
          WRITE(NOUT,'(''01D VAR SINGLE LEVEL PARAM. FB IS OFF'')')
        ENDIF
        IF(LTO1DUF )        THEN
          WRITE(NOUT,'(''01D VAR UPPER LEVEL PARAM. FB IS ON '')')
        ELSE
          WRITE(NOUT,'(''01D VAR UPPER LEVEL PARAM. FB IS OFF'')')
        ENDIF
        IF(LTOBICF )        THEN
          WRITE(NOUT,'(''0BIAS CORRECTION PARAM. FB IS ON '')')
        ELSE
          WRITE(NOUT,'(''0BIAS CORRECTION PARAM. FB IS OFF'')')
        ENDIF
        IF(LSTO1DVT)        THEN
          WRITE(NOUT,'(''01D VAR RET. TEMPs FEEDBACK IS ON '')')
        ELSE
          WRITE(NOUT,'(''01D VAR RET. TEMPs FEEDBACK IS OFF'')')
        ENDIF
      ELSE
        WRITE(NOUT,'(''0TOVS PRESAT FEEDBACK IS OFF '')')
      ENDIF

      IF(LPREASFB)        THEN
        WRITE(NOUT,'(''0LEVEL-1C PRESAT FEEDBACK IS ON '')')
        IF(LPREASBI)        THEN
          WRITE(NOUT,'(''0PRESAT BIAS FB IS ON '')')
        ELSE
          WRITE(NOUT,'(''0PRESAT BIAS FB IS OFF'')')
        ENDIF
        IF(LPREASSD)        THEN
          WRITE(NOUT,'(''0PRESAT SD FB IS ON '')')
        ELSE
          WRITE(NOUT,'(''0PRESAT SD FB IS OFF'')')
        ENDIF
        IF(LPREASFG)        THEN
          WRITE(NOUT,'(''0PRESAT FG DEPARTURE FB IS ON '')')
        ELSE
          WRITE(NOUT,'(''0PRESAT FG DEPARTURE FB IS OFF'')')
        ENDIF
        IF(LAT1DVF )        THEN
          WRITE(NOUT,'(''01D VAR RELATED PARAM. FB IS ON '')')
        ELSE
          WRITE(NOUT,'(''01D VAR RELATED PARAM. FB IS OFF'')')
        ENDIF
        IF(LAT1DSF )        THEN
          WRITE(NOUT,'(''01D VAR SINGLE LEVEL PARAM. FB IS ON '')')
        ELSE
          WRITE(NOUT,'(''01D VAR SINGLE LEVEL PARAM. FB IS OFF'')')
        ENDIF
        IF(LAT1DUF )        THEN
          WRITE(NOUT,'(''01D VAR UPPER LEVEL PARAM. FB IS ON '')')
        ELSE
          WRITE(NOUT,'(''01D VAR UPPER LEVEL PARAM. FB IS OFF'')')
        ENDIF
        IF(LATBICF )        THEN
          WRITE(NOUT,'(''0BIAS CORRECTION PARAM. FB IS ON '')')
        ELSE
          WRITE(NOUT,'(''0BIAS CORRECTION PARAM. FB IS OFF'')')
        ENDIF
        IF(LSTO1DVT)        THEN
          WRITE(NOUT,'(''01D VAR RET. TEMPs FEEDBACK IS ON '')')
        ELSE
          WRITE(NOUT,'(''01D VAR RET. TEMPs FEEDBACK IS OFF'')')
        ENDIF
      ELSE
        WRITE(NOUT,'(''0LEVEL-1C PRESAT FEEDBACK IS OFF '')')
      ENDIF

      IF(LPRESSFB)        THEN
        WRITE(NOUT,'(''0PRE SSMI/TRMM FEEDBACK IS ON '')')
        IF(LNEWSTSPD)       THEN
          WRITE(NOUT,'(''0NEW STYLE PRE SSMI/TRMM DIFFERENCES'',
     &                 '' FB IS ON '')')
        ELSE
          WRITE(NOUT,'(''0NEW STYLE PRE SSMI/TRMM DIFFERENCES'',
     &                 '' FB IS OFF'')')
        ENDIF
        IF(LPRESSFD)        THEN
          WRITE(NOUT,'(''0PRE SSMI/TRMM FINAL DEPARTURE'',
     &                 '' FB IS ON '')')
        ELSE
          WRITE(NOUT,'(''0PRE SSMI/TRMM FINAL DEPARTURE'',
     &                 '' FB IS OFF'')')
        ENDIF
        IF(LPRESSBI)        THEN
          WRITE(NOUT,'(''0PRE SSMI/TRMM BIAS FB IS ON '')')
        ELSE
          WRITE(NOUT,'(''0PRE SSMI/TRMM BIAS IS OFF'')')
        ENDIF
        IF(LSS1DSF )        THEN
          WRITE(NOUT,'(''0SSMI/TRMM 1D VAR SINGLE LEVEL PAR FB'',
     &                 '' IS ON '')')
        ELSE
          WRITE(NOUT,'(''0SSMI/TRMM 1D VAR SINGLE LEVEL PAR FB'',
     &                 '' IS OFF'')')
        ENDIF
        IF(LSS1DUF )        THEN
          WRITE(NOUT,'(''0SSMI/TRMM 1D VAR UPPER LEVEL PAR FB'',
     &                 '' IS ON '')')
        ELSE
          WRITE(NOUT,'(''0SSMI/TRMM 1D VAR UPPER LEVEL PAR FB'',
     &                 '' IS OFF'')')
        ENDIF
        IF(LSS1DVCF)        THEN
          WRITE(NOUT,'(''0SSMI/TRMM 1D VAR COST FB IS ON '')')
        ELSE
          WRITE(NOUT,'(''0SSMI/TRMM 1D VAR COST FB IS OFF'')')
        ENDIF
        IF(LSS1DVF )        THEN
          WRITE(NOUT,'(''0SSMI/TRMM 1D VAR RET. FEEDBACK IS ON '')')
        ELSE
          WRITE(NOUT,'(''0SSMI/TRMM 1D VAR RET. FEEDBACK IS OFF'')')
        ENDIF
      ELSE
        WRITE(NOUT,'(''0PRE SSMI/TRMM FEEDBACK IS OFF '')')
      ENDIF

      IF(LPRESCFB)        THEN
        WRITE(NOUT,'(''0PRESCAT FEEDBACK IS ON '')')
      ELSE
        WRITE(NOUT,'(''0PRECSAT FEEDBACK IS OFF '')')
      ENDIF

      IF(LSINGFBF)        THEN
        WRITE(NOUT,'(''0SINGLE FEEDBACK BUFR FILE IS OUTPUT '')')
      ELSE
        WRITE(NOUT,'(''0MULTIPLE FEEDBACK BUFR FILES ARE OUTPUT '')')
      ENDIF

      IF(LNEWSFES)        THEN
        WRITE(NOUT,'(''0NEW STYLE FLAG, EVENT AND STATUS FEEDBACK'',
     &   '' IS ON '')')
      ELSE
        WRITE(NOUT,'(''0OLD STYLE FLAG, EVENT AND STATUS FEEDBACK'',
     &   '' IS ON '')')
      ENDIF

      IF(LNEWFLST)        THEN
        WRITE(NOUT,'(''0NEW BUFR FLAG STRUCTURE IS ON '')')
      ELSE
        WRITE(NOUT,'(''0OLD BUFR FLAG STRUCTURE IS ON '')')
      ENDIF

      IF(LNBUFRTB)        THEN
        WRITE(NOUT,'(''0NEW BUFR FLAG, EVENT AND STATUS TABLES'',
     &   '' ARE USED '')')
      ELSE
        WRITE(NOUT,'(''0OLD BUFR FLAG, EVENT AND STATUS TABLES'',
     &   '' ARE USED '')')
      ENDIF

      IF(LBUFRCOM)        THEN
        WRITE(NOUT,'(''0BUFR COMPRESSION IS ON FOR:'')')
        DO JBS = 0,NMXBSTN
          IF(NBUFCPKT(JBS).GT.1)   THEN
            WRITE(NOUT,'('' BUFR SUBTYPE:'',I10)') JBS
            WRITE(NOUT,'('' NO. OF ELEM.:'',I10)') NBUFCELM(JBS)
            WRITE(NOUT,'('' NO. OF PAKT.:'',I10)') NBUFCPKT(JBS)
            WRITE(NOUT,'('' NO. OF PLTF.:'',I10)') NBUFCPFM(JBS)
          ENDIF
        ENDDO
      ELSE
        WRITE(NOUT,'(''0BUFR COMPRESSION IS OFF'')')
      ENDIF

      IF(LBITSHIF)        THEN
        WRITE(NOUT,'(''01 BIT SHIFT OPTION IS ON'')')
      ELSE
        WRITE(NOUT,'(''01 BIT SHIFT OPTION IS OFF'')')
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

      IF(LAIREPSQ)         THEN
        WRITE(NOUT,'(''0AIREPs TO BE ENCODED AS SQUARE REPORTS'')')
      ELSE
        WRITE(NOUT,'(''0AIREPs TO BE ENCODED AS NORMAL REPORTS'')')
      ENDIF
      IF(LSATOBSQ)         THEN
        WRITE(NOUT,'(''0SATOBs TO BE ENCODED AS SQUARE REPORTS'')')
      ELSE
        WRITE(NOUT,'(''0SATOBs TO BE ENCODED AS NORMAL REPORTS'')')
      ENDIF

      IF(LFDBKMUP)         THEN
        WRITE(NOUT,'(''0OBS. PARAMETERS TO BE MATCHED UP:'')')
        IF(LFDBKOCC)         THEN
          WRITE(NOUT,'('' OBS./CODE TYPE'')')
        ENDIF
        IF(LFDBKDTC)         THEN
          WRITE(NOUT,'('' OBS. DATE/TIME'')')
        ENDIF
        IF(LFDBKPOC)         THEN
          WRITE(NOUT,'('' OBS. POSITION'')')
        ENDIF
        IF(LFDBKSIC)         THEN
          WRITE(NOUT,'('' OBS. STATION ID.'')')
        ENDIF
      ELSE
        WRITE(NOUT,'(''0OBS. PARAMETERS NOT TOBE MATCHED UP'')')
      ENDIF

!*          2.10  NO AND LIST OF ACCEPTABLE BUFR EDITIONS

      WRITE(NOUT,'('' NO. OF ACCEPTABLE BUFR EDITIONS :'',I10)')
     &                NPBUFRE
      WRITE(NOUT,'('' LIST OF ACCEPTABLE BUFR EDITIONS:'',I10)')
     &                NBUFRED(  1)
      DO JBE = 2 , NPBUFRE
        WRITE(NOUT,'(''                                  '',I10)')
     &   NBUFRED(JBE)
      ENDDO

      WRITE(NOUT,'(''0'')')
!*
!-----------------------------------------------------------------------

!        3.       RETURN
!                 ------

      RETURN
      END SUBROUTINE PRAMBBFB
