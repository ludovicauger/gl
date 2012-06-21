      SUBROUTINE PRAMBTOL

!**** SUBROUTINE PRAMBTOL - PRINT THE PREAMBLE FOR TOOLS

!        D. VASILJEVIC   ECMWF     28/9/94

!     PURPOSE
!     -------

!        PRINT THE PREAMBLE TO THE DATA ASSIMILATION
!     PRE-PROCESSING TOOLS RUN

!**   INTERFACE
!     ---------


!        PRAMBTOL IS CALLED FROM PREAMB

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



      USE COMBUFR  , ONLY : NBUFRED  ,NPBUFRE  ,LBUFRFC  ,LBSSPLIT ,
     &            LHATBUEN ,LBFCFAIL
      USE YOMCMA   , ONLY : NDEPLISL ,NDEPLIST ,NODEPT   ,NRESUPD  ,
     &            NUSDUPD  ,NOSIMUL  ,NO1DVLV  ,NO1DVVA  ,NO1DVSLV ,
     &            NO1DVLVA ,NO1DVVAA ,NO1DVSLVA,NO1DVLVS ,NO1DVVAS ,
     &            NO1DSLVS ,NOMODLV  ,NOMODUV  ,NOMODSV  ,LMODPRF  ,
     &            LMPSYNOP ,LMPAIREP ,LMPSATOB ,LMPDRIBU ,LMPTEMP  ,
     &            LMPPILOT ,LMPSATEM ,LMPPAOB  ,LMPSCAT  ,LMPRRAWR ,
     &            LTOVSOH  ,LTOPASS  ,LTO1DVA  ,LTO1DSL  ,LTO1DUL  ,
     &            LTOBICO  ,LSSMIOH  ,LSSPASS  ,LSS1DVA  ,LSS1DSL  ,
     &            LSS1DUL  ,LATOVOH  ,LATPASS  ,LAT1DVA  ,LAT1DSL  ,
     &            LAT1DUL  ,LATBICO
      USE YOMGLP   , ONLY : L3DVAR   ,LINCREM  ,LCANARI  ,NANDAT   ,
     &            NANTIM
      USE COMTOOLS , ONLY : LBUFTOOL ,LSPLITR  ,LBUGDE   ,LBUGEN   ,
     &            LBUGKY   ,LBUGRE   ,LCMATOOL ,LSIMTOOL ,LSIMCONV
      USE PARDIA   , ONLY : JPMXSRLL
      USE COMDIA   , ONLY : LOPRCMA  ,LOPRCMD  ,LOPRBUFR ,LCONVER  ,
     &            LFBDVOUT ,LUV2W    ,LANYPR   ,RDINLAT  ,RDISLAT  ,
     &            RDIWLON  ,RDIELON  ,NOCTRQ   ,NBURAN1  ,NBURAN2  ,
     &            NSKIPBR
      USE YOMNUMC  , ONLY : RALPHA   ,RBETA    ,RGAMA
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
!*
!-----------------------------------------------------------------------

!        1.       PRESET
!                 ------

!*
!-----------------------------------------------------------------------

!        2.       TOOLS PREAMBLE
!                 --------------


!*          2.1   BUFR TOOL

      IF(LBUFTOOL)         THEN
        WRITE(NOUT,'(''0BUFR TOOLS'')')

!*          2.1.1 SPLIT REPORTS

        IF(LSPLITR)        THEN
          WRITE(NOUT,'(''0BUFR REPORTS SPLITTING'')')
          IF(LBSSPLIT)       THEN
            WRITE(NOUT,'(''0BUFR SOFTWARE MULTI SUBSET'',
     &       '' SPLIT IS ON'')')
          ELSE
            WRITE(NOUT,'(''0BUFR SOFTWARE MULTI SUBSET'',
     &       '' SPLIT IS OFF'')')
          ENDIF
          IF(LHATBUEN)       THEN
            WRITE(NOUT,'(''0HAT BUFR ENCODER IS ON'')')
          ELSE
            WRITE(NOUT,'(''0BUFR LIB ENCODER IS ON'')')
          ENDIF
        ENDIF

!*          2.1.2 PRINT REPORTS

        IF(LOPRBUFR)       THEN
          WRITE(NOUT,'(''0BUFR REPORTS PRINTING'')')
          WRITE(NOUT,'('' FOR THE AREA AND OBS./SUBTYPE:'')')
          WRITE(NOUT,'('' NORTH LAT.  :'',F10.2)') RDINLAT
          WRITE(NOUT,'('' SOUTH LAT.  :'',F10.2)') RDISLAT
          WRITE(NOUT,'('' WEST LON.   :'',F10.2)') RDIWLON
          WRITE(NOUT,'('' EAST LON.   :'',F10.2)') RDIELON
          WRITE(NOUT,'('' TYPE/SUBTYPE:'',I5)') NOCTRQ
        ENDIF

!*          2.1.3 DEBUG DECODER

        IF(LBUGDE)        THEN
          WRITE(NOUT,'(''0BUFR DECODER DEBUGGING'')')
        ENDIF

!*          2.1.4 DEBUG ENCODER

        IF(LBUGEN)        THEN
          WRITE(NOUT,'(''0BUFR ENCODER DEBUGGING'')')
          IF(LBUGKY)        THEN
            WRITE(NOUT,'('' BUFR KEY CASE'')')
          ELSE  
            WRITE(NOUT,'('' BUFR REPORT CASE'')')
          ENDIF
        ENDIF

!*          2.1.5 DEBUG DECODER (FOR RANGE)

        IF(LBUGRE)        THEN
          WRITE(NOUT,'(''0BUFR DECODER DEBUGGING (FOR RANGE)'')')
        ENDIF

!*          2.3.6 OBS. TO BE SKIPPED

        IC = 0
 2361   CONTINUE
        IC = IC +1
        IF(IC.GT.JPMXSRLL)                           GO TO 237
        IF(NSKIPBR(IC).NE.0)         THEN
          WRITE(NOUT,'(''0BUFR REPORT NO.: '',I10,
     &     '' TO BE SKIPPED'')')       NSKIPBR(IC)
          GO TO 2361
        ENDIF

!*          2.3.7 OBS. RANGE TO BE WRITTEN OUT

 237    CONTINUE
        IF(NBURAN1.NE.0.AND.
     &   NBURAN2.NE.0     )         THEN
          WRITE(NOUT,'(''0BUFR REPORT(S) FROM: '',I10,'' TO '',I10,
     &     '' TO BE WRITTEN OUT FOR DEBUGGING'')')
     &     NBURAN1,NBURAN2
        ENDIF

!*          2.3.8 OBS. TO BE SKIPPED

        IF(LBUFRFC)                   THEN  
          WRITE(NOUT,'(''0BUFR FORMAT CHECKING IS ON'')')
          IF(LBFCFAIL)                   THEN
             WRITE(NOUT,'('' WITH FAIL SWITCH ON'')')
          ELSE
             WRITE(NOUT,'('' WITH FAIL SWITCH OFF'')')
          ENDIF
        ELSE
          WRITE(NOUT,'(''0BUFR FORMAT CHECKING IS OFF'')')
        ENDIF
      ENDIF

!*          2.2   CMA TOOL

      IF(LCMATOOL)         THEN
        WRITE(NOUT,'(''0CMA TOOLS'')')

!*          2.2.1 DDR PRINT

        IF(LOPRCMD)       THEN
          WRITE(NOUT,'(''0CMA DDR PRINTING'')')
        ENDIF

!*          2.2.2 REPORT PRINT

        IF(LOPRCMA)       THEN
          WRITE(NOUT,'(''0CMA REPORTS PRINTING'')')
          WRITE(NOUT,'('' FOR THE AREA AND OBS./SUBTYPE:'')')
          WRITE(NOUT,'('' NORTH LAT.  :'',F10.2)') RDINLAT
          WRITE(NOUT,'('' SOUTH LAT.  :'',F10.2)') RDISLAT
          WRITE(NOUT,'('' WEST LON.   :'',F10.2)') RDIWLON
          WRITE(NOUT,'('' EAST LON.   :'',F10.2)') RDIELON
          WRITE(NOUT,'('' TYPE/SUBTYPE:'',I5)') NOCTRQ
        ENDIF

!*          2.2.3 CONVERGENCE TEST

        IF(LCONVER)       THEN
          WRITE(NOUT,'(''0CONVERGENCE TEST'')')
          WRITE(NOUT,'('' FOR THE AREA AND OBS./SUBTYPE:'')')
          WRITE(NOUT,'('' NORTH LAT.  :'',F10.2)') RDINLAT
          WRITE(NOUT,'('' SOUTH LAT.  :'',F10.2)') RDISLAT
          WRITE(NOUT,'('' WEST LON.   :'',F10.2)') RDIWLON
          WRITE(NOUT,'('' EAST LON.   :'',F10.2)') RDIELON
          WRITE(NOUT,'('' TYPE/SUBTYPE:'',I5)')    NOCTRQ
          IF(LFBDVOUT)      THEN
            WRITE(NOUT,'(''0F.B/D.V RUN (PRINT) STYLE'')')
            IF(LUV2W)         THEN
              WRITE(NOUT,'(''0U,V CONVERSION TO WIND IS ON'')')
            ENDIF
          ELSE
            WRITE(NOUT,'(''0STANDARD RUN (PRINT) STYLE'')')
            IF(LANYPR)        THEN
              WRITE(NOUT,'('' WITH PRINTING ALL DATA'')')
            ELSE
              WRITE(NOUT,'('' WITH COOEFICIENTS:'')')
              WRITE(NOUT,'('' ALPHA: '',F10.5)') RALPHA
              WRITE(NOUT,'('' BETA : '',F10.5)') RBETA
              WRITE(NOUT,'('' GAMA : '',F10.5)') RGAMA
            ENDIF
          ENDIF
        ENDIF

!*          2.2.4 ANALYSIS TYPE


!*          2.2.41CANARI

        IF(LCANARI)        THEN
          WRITE(NOUT,'(''0CANARI ANALYSIS RUN CMA'')')

!*          2.2.42ANALYSIS TYPE

        ELSE
          IF(L3DVAR)         THEN
            WRITE(NOUT,'(''03D VARAITIONAL ANALYSIS RUN CMA'')')
          ELSE
            WRITE(NOUT,'(''04D VARAITIONAL ANALYSIS RUN CMA'')')
          ENDIF

!*          2.2.43NO. OF SIMULATIONS

          WRITE(NOUT,'('' NO. OF SIMULATIONS DONE:'',I5)') NOSIMUL
        ENDIF

!*          2.2.5 INCREMENTAL/NON-INCREMENTAL APPROACH

        IF(LINCREM)        THEN
          WRITE(NOUT,'(''0CMA INTENDED/USED IN'',
     &     '' INCREMENTAL APPROACH'')')
          WRITE(NOUT,'('' WITH NO. OF PLANNED/USED UPDATES:'',
     &     2(I5,1X))') NRESUPD,NUSDUPD
        ENDIF

!*          2.2.6 ADDITIONAL DEPARTURES AVAILABLE

        WRITE(NOUT,'(''0NO. ADDITIONAL DEPARTURES AVAILABLE:'',I5)')
     &   NODEPT
        IF(NODEPT.GT.0)    THEN
          WRITE(NOUT,'('' LIST OF SIMULATIONS FOR WHICH DEPARTURES'',
     &     '' ARE SAVED'')')
          DO JDEP = 0,NDEPLISL
            IF(JDEP.LT.NOSIMUL)          THEN
              IF(NDEPLIST(JDEP).EQ.1)      THEN
                WRITE(NOUT,'('' SIMULATION NO.:'',I5)') JDEP
              ENDIF
            ENDIF
          ENDDO
        ENDIF

!*          2.2.7 DATE/TIME

        WRITE(NOUT,'(''0CMA FOR ANALYSIS DATE:'',I10)') NANDAT
        WRITE(NOUT,'('' CMA FOR ANALYSIS TIME:'',I10)') NANTIM

!*          2.2.8 NO. OF 1D VAR RETRIEVED LEVELS

        WRITE(NOUT,'(''0NO. OF 1D VAR (TOVS) RETRIEVED LEVs. :''
     &   ,                  I5)') NO1DVLV
        WRITE(NOUT,'(''0NO. OF 1D VAR (LEVEL-1C) RETRIEVED LEVs.:''
     &   ,                  I5)') NO1DVLVA
        WRITE(NOUT,'(''0NO. OF 1D VAR (SSMI/TRMM) RETRIEVED LEVs. :''
     &   ,                  I5)') NO1DVLVS

!*          2.2.9 NO. OF 1D VAR UPPERAIR RETRIEVED VARIABLES

        WRITE(NOUT,'(''0NO. OF 1D VAR (TOVS) UPPERAIR RETREIVED''
     &   ,               '' VAR. :'',I5)') NO1DVVA
        WRITE(NOUT,'(''0NO. OF 1D VAR (LEVEL-1C) U.AIR RETREIVED''
     &   ,               '' VAR.:'',I5)')  NO1DVVAA
        WRITE(NOUT,'(''0NO. OF 1D VAR (SSMI/TRMM) UPPERAIR RETREIVED''
     &   ,               '' VAR. :'',I5)') NO1DVVAS

!*          2.2.10NO. OF 1D VAR SINGLE LEVEL RETRIEVED VARIABLES

        WRITE(NOUT,'(''0NO. OF 1D VAR (TOVS) SINGLE LEVEL RETREIVED''
     &   ,               '' VAR. :'',I5)') NO1DVSLV
        WRITE(NOUT,'(''0NO. OF 1D VAR (LEVEL-1C) SGL LEV RETREIVED''
     &   ,               '' VAR.:'',I5)')  NO1DVSLVA
        WRITE(NOUT,'(''0NO. OF 1D VAR (SSMI/TRMM) SINGLE LEVEL''
     &   ,               '' RETREIVED VAR. :'',I5)') NO1DSLVS

!*          2.2.11 MODEL PROFILE

        IF(LMODPRF)       THEN
          WRITE(NOUT,'(''0MODEL PROFILE PRESENT FOR:'')')
          IF(LMPSYNOP)      THEN 
            WRITE(NOUT,'('' SYNOPS'')')
          ENDIF
          IF(LMPAIREP)      THEN 
            WRITE(NOUT,'('' AIREPS'')')
          ENDIF
          IF(LMPSATOB)      THEN 
            WRITE(NOUT,'('' SATOBS'')')
          ENDIF
          IF(LMPDRIBU)      THEN 
            WRITE(NOUT,'('' DRIBUS'')')
          ENDIF
          IF(LMPTEMP )      THEN 
            WRITE(NOUT,'('' TEMPS'')')
          ENDIF
          IF(LMPPILOT)      THEN 
            WRITE(NOUT,'('' PILOTS'')')
          ENDIF
          IF(LMPSATEM)      THEN 
            WRITE(NOUT,'('' SATEMS'')')
          ENDIF
          IF(LMPPAOB )      THEN 
            WRITE(NOUT,'('' PAOBS'')')
          ENDIF
          IF(LMPSCAT )      THEN 
            WRITE(NOUT,'('' SCATS'')')
          ENDIF
          IF(LMPRRAWR)      THEN 
            WRITE(NOUT,'('' RAW RADIANCES'')')
          ENDIF

          WRITE(NOUT,'(''0NO. OF MODEL SURFACE VARs.:'',I5)') NOMODSV
          WRITE(NOUT,'(''0NO. OF MODEL LEVELS       :'',I5)') NOMODLV
          WRITE(NOUT,'(''0NO. OF MODEL UPP.AIR VARs.:'',I5)') NOMODUV
        ELSE
          WRITE(NOUT,'(''0MODEL PROFILE NOT PRESENT'')')
        ENDIF
      ENDIF

!*          2.2.12 TOVS/SSMI/TRMM/LEVEL-1C EXTENDED OPTIONAL HEADER

      IF(LTOVSOH)       THEN
        WRITE(NOUT,'(''0EXTENDED TOVS OPTIONAL HEADER PRESENT'',
     &   '' WITH: '')')
        IF(LTOPASS)       THEN
          WRITE(NOUT,'(''    PASS ON PARAMETERS'')')
        ENDIF
        IF(LTO1DVA)       THEN
          WRITE(NOUT,'(''    1D VAR RELATED PARAMETERS'')')
        ENDIF
        IF(LTO1DSL)       THEN
          WRITE(NOUT,'(''    1D VAR SINGLE LEVEL PARAMETERS'')')
        ENDIF
        IF(LTO1DUL)       THEN
          WRITE(NOUT,'(''    1D VAR UPPER LEVEL PARAMETERS'')')
        ENDIF
        IF(LTOBICO)       THEN
          WRITE(NOUT,'(''    BIAS CORRECTION SECTION'')')
        ENDIF
      ELSE
        WRITE(NOUT,'(''0EXTENDED TOVS OPTIONAL HEADER NOT PRESENT'')')
      ENDIF
      IF(LSSMIOH)       THEN
        WRITE(NOUT,'(''0EXTENDED SSMI/TRMM OPTIONAL HEADER PRESENT'',
     &   '' WITH: '')')
        WRITE(NOUT,'(''    MANDATORY PART'')')
        IF(LSSPASS)       THEN
          WRITE(NOUT,'(''    PASS ON PARAMETERS'')')
        ENDIF
        IF(LSS1DVA)       THEN
          WRITE(NOUT,'(''    1D VAR RELATED PARAMETERS'')')
        ENDIF
        IF(LSS1DSL)       THEN
          WRITE(NOUT,'(''    1D VAR SINGLE LEVEL PARAMETERS'')')
        ENDIF
        IF(LSS1DUL)       THEN
          WRITE(NOUT,'(''    1D VAR UPPER LEVEL PARAMETERS'')')
        ENDIF
      ELSE
        WRITE(NOUT,'(''0EXTENDED SSMI/TRMM OPTIONAL HEADER'',
     &               '' NOT PRESENT'')')
      ENDIF
      IF(LATOVOH)       THEN
        WRITE(NOUT,'(''0EXTENDED LEVEL-1C OPTIONAL HEADER PRESENT'',
     &   '' WITH: '')')
        IF(LATPASS)       THEN
          WRITE(NOUT,'(''    PASS ON PARAMETERS'')')
        ENDIF
        IF(LAT1DVA)       THEN
          WRITE(NOUT,'(''    1D VAR RELATED PARAMETERS'')')
        ENDIF
        IF(LAT1DSL)       THEN
          WRITE(NOUT,'(''    1D VAR SINGLE LEVEL PARAMETERS'')')
        ENDIF
        IF(LAT1DUL)       THEN
          WRITE(NOUT,'(''    1D VAR UPPER LEVEL PARAMETERS'')')
        ENDIF
        IF(LATBICO)       THEN
          WRITE(NOUT,'(''    BIAS CORRECTION SECTION'')')
        ENDIF
      ELSE
        WRITE(NOUT,'(''0EXTENDED LEVEL-1C OPT HEAD NOT PRESENT'')')
      ENDIF
!*          2.3   SIM. OBS. TOOL

      IF(LSIMTOOL)         THEN
        WRITE(NOUT,'(''0SIMULATED OBS. TOOLS'')')
        IF(LSIMCONV)      THEN 
          WRITE(NOUT,'('' CONVERT STANDARD SIM. OBS REPRTS TO ONES'',
     &     '' SUITABLE FOR BUFRisation'')')
        ENDIF
      ENDIF

!*          2.4   	NO. AND LIST OF ACCEPTABLE BUFR EDITIONS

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
      END SUBROUTINE PRAMBTOL
