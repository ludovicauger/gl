      SUBROUTINE PRAMBCFB

!**** SUBROUTINE PRAMBCFB - PRINT THE PREAMBLE FOR OLD CMA FEEDBACK

!        D. VASILJEVIC   ECMWF     28/9/94

!     PURPOSE
!     -------

!        PRINT THE PREAMBLE TO THE DATA ASSIMILATION
!     PRE-PROCESSING OLD CMA FEEDBACK RUN

!**   INTERFACE
!     ---------


!        PRAMBCFB IS CALLED FROM PREAMB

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
     &            NO1DSLVS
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
      USE PARDIA   , ONLY : JPMXSRLL
      USE COMDIA   , ONLY : LOPRCMA  ,LOPRCMD  ,RDINLAT  ,RDISLAT  ,
     &            RDIWLON  ,RDIELON  ,NOCTRQ   ,NSKIPBR
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
!*
!-----------------------------------------------------------------------

!        1.       PRESET
!                 ------

!*
!-----------------------------------------------------------------------

!        2.       CMA/BUFR FEEDBACK PREAMBLE
!                 --------------------------


!*          2.1   VARIATIONAL ANALYSIS TYPE OF CMA FEEDBACK


!*          2.1.1 3D/4D RUN

      IF(L3DVAR)         THEN
        WRITE(NOUT,'(''03D VARIATIONAL ANALYSIS'',
     &   '' OLD CMA FEEDBACK RUN'')')
      ELSE
        WRITE(NOUT,'(''04D VARIATIONAL ANALYSIS'',
     &   '' OLD CMA FEEDBACK RUN'')')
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

!*          2.2   INPUT OBS. FILES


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

      IF(LOPRCMD)          THEN
        WRITE(NOUT,'(''0PRINT OF CMA DDRS REQUESTED'')')
      ENDIF
      IF(LOPRCMA)          THEN
        WRITE(NOUT,'(''0PRINT OF CMA REPORTS REQUESTED'')')
      ENDIF
      IF(LOPRCMA)          THEN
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
      IF(IC.GT.JPMXSRLL)                           GO TO 240
      IF(NSKIPBR(IC).NE.0)         THEN
        WRITE(NOUT,'(''0CMA REPORT NO.: '',I10,
     &   '' TO BE SKIPPED'')')       NSKIPBR(IC)
        GO TO 2351
      ENDIF

!*          2.4   TIME SLOT PARAMETERS

 240  CONTINUE
      WRITE(NOUT,'(''0CENTRAL DAY AND HOUR:'',2I4)')
     &                NCENDA , NCENHO
      WRITE(NOUT,'('' TIME SLOT USED :'',I4,'' HOURS'')') NTIMSL
      WRITE(NOUT,'('' NUMBER OF TIME SLOTS :'',I4)')      NOTSL
      WRITE(NOUT,'('' NUMBER OF CMA FILES :'',I4)')       NOCMA
      WRITE(NOUT,'(''0'')')
!*
!-----------------------------------------------------------------------

!        3.       RETURN
!                 ------

      RETURN
      END SUBROUTINE PRAMBCFB
