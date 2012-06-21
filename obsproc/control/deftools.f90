      SUBROUTINE DEFTOOLS

!**** SUBROUTINE DEFTOOLS - DEFINE CONTROL PARAMETERS FOR TOOLS RUN

!        D. VASILJEVIC  ECMWF     22/2/94

!     PURPOSE
!     -------

!        DEFINE CONTROL PARAMETERS FOR TOOLS RUN

!**   INTERFACE
!     ---------

!        DEFTOOLS IS CALLED FROM DEFRUN

!     METHOD
!     ------

!        DEFAULT VALUES ARE ASSIGNED TO THE TOOLS RUN CONTROL
!     PARAMETERS. THE NAMELIST(s) ARE THEN READ, PERMITTING THE USER
!     TO OVERRIDE THE DEFAULTS. THE NAMELIST VALUES ARE THEN CHECKED
!     FOR CONSISTENCY.

!     EXTERNALS
!     ---------

!        READNL  - READ NAMELIST
!        SUCMAD1 - DEFINE CMA DDR 1
!        SUCMAD2 - DEFINE CMA DDR 2
!        DDRCMA  - GET INFORMATIONS FROM CMA DDRs

!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : NO1DVLV  ,NO1DVVA  ,NO1DVSLV ,NO1DVLVA ,
     &            NO1DVVAA ,NO1DVSLVA,NO1DVLVS ,NO1DVVAS ,NO1DSLVS ,
     &            LICMAMER ,LOCMAMER
      USE YOMOCMA  , ONLY : LIOCMMER ,LOOCMMER
      USE COMBUFR  , ONLY : LCONVF   ,LTOVSF   ,LATOVF   ,LSCATF   ,
     &            LSSMIF   ,LGEOSF   ,LAUXBF   ,LFDBBF   ,LTEMBF   ,
     &            LBUFRFC  ,LBIGVALU ,LSPEEDUP ,LBOPRPRO ,LIBUFMER ,
     &            LOBUFMER ,LBSSPLIT ,LBSCOMPR ,LHATBUEN ,LBFCFAIL ,
     &            LBIGVALUE
      USE YOMSIM   , ONLY : LSIMULF
      USE YOMMKCMA , ONLY : LSINOSOL
      USE YOMGLP   , ONLY : NMX6HTSL
      USE COMTOOLS , ONLY : LBUFTOOL ,LSPLITR  ,LBUGDE   ,LBUGEN   ,
     &            LBUGKY   ,LBUGRE   ,LCMATOOL ,LCMAFD   ,LSIMTOOL ,
     &            LSIMCONV
      USE PARDIA   , ONLY : JPMXSRLL
      USE COMDIA   , ONLY : LOPRCMA  ,LOPRBUFR ,LDATCO   ,LCONVER  ,
     &            LCONTEP  ,LFBDVOUT ,LUV2W    ,LANYPR   ,LRMS     ,
     &            RDINLAT  ,RDISLAT  ,RDIWLON  ,RDIELON  ,NOCTRQ   ,
     &            NOBNUM   ,NBURAN1  ,NBURAN2  ,NSKIPBR
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
!*

!        1.        TOOLS: DEFINE DEFAULT VALUES
!                  ----------------------------


!*          1.0    TOOL TYPES

      LCMATOOL = .FALSE.
      LBUFTOOL = .FALSE.
      LSPLITR  = .FALSE.
      LBUGDE   = .FALSE.
      LBUGEN   = .FALSE.
      LBUGKY   = .FALSE.
      LBUGRE   = .FALSE.
      LSIMTOOL = .FALSE.
      LSIMCONV = .FALSE.

!*          1.1    INPUT OBS. FILES

      DO JBF = 1 , NMX6HTSL
        LCONVF (JBF)   =.TRUE.
        LTOVSF (JBF)   =.TRUE.
        LATOVF (JBF)   =.FALSE.
        LSCATF (JBF)   =.TRUE.
        LSSMIF (JBF)   =.FALSE.
        LGEOSF (JBF)   =.FALSE.
        LAUXBF (JBF)   =.FALSE.
        LSIMULF(JBF)   =.FALSE.
      ENDDO
      LFDBBF   =.FALSE.
      LTEMBF   =.TRUE.
      LCMAFD   =.FALSE.

!*          1.2    DIAGNOSTICS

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
      NOBNUM  =  0
      NBURAN1 =  0
      NBURAN2  = 0
      LFBDVOUT=.FALSE.
      LANYPR  =.FALSE.
      LUV2W   =.FALSE.
      DO JSET = 1 , JPMXSRLL
        NSKIPBR(JSET) = 0
      ENDDO

!*          1.3    BUFR FORMAT CHECKING

      LBUFRFC  = .TRUE.
      LBFCFAIL = .TRUE.
      LBIGVALU = .FALSE.
      LBIGVALUE= .FALSE.
      LSPEEDUP = .TRUE.
      LBSSPLIT = .FALSE.
      LBSCOMPR = .FALSE.
      LHATBUEN = .TRUE.
      LBOPRPRO = .FALSE.

!*          1.4    CMA/BUFR OBS. MEMORY RESIDENT

      LICMAMER= .FALSE.
      LIOCMMER= .FALSE.
      LIBUFMER= .FALSE.
      LOCMAMER= .FALSE.
      LOOCMMER= .FALSE.
      LOBUFMER= .FALSE.

!*          1.5    NO. OF 1D VAR LEVELS/VARIABLES

      NO1DVLV  =      40
      NO1DVVA  =       5
      NO1DVSLV =      16

      NO1DVLVA =      40
      NO1DVVAA =       5
      NO1DVSLVA=      16

      NO1DVLVS =      40
      NO1DVVAS =       7
      NO1DSLVS =      15
!*
!-----------------------------------------------------------------------

!        2.        OVERRIDE DEFAULT VALUES
!                  -----------------------


!*          2.1    OVERRIDE DIAGNOSTICS VALUES

      CALL READNL('NAMGLP')
      CALL READNL('NAMTOOLS')
      CALL READNL('NAMDIA')
      CALL READNL('NAMBUFR')
      CALL READNL('NAMCMA')
      CALL READNL('NAMSIM')
!*
!-----------------------------------------------------------------------

!        3.        ADJUST AND CROSS CHECK VALUES
!                  -----------------------------


!*          3.1    ADDJUST VALUES OF LATS AND LONS

      ZEPSMAC=1.E-10
      IF(LOPRBUFR.OR.LOPRCMA)             THEN
        RDINLAT = RDINLAT + ZEPSMAC
        RDISLAT = RDISLAT - ZEPSMAC
        RDIWLON = RDIWLON - ZEPSMAC
        RDIELON = RDIELON + ZEPSMAC
      ENDIF

!*          3.3    CHECK FOR VALID DIAGNOSTICS OBSERVATION AREA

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
!*
!-----------------------------------------------------------------------

!        4.        IF CMATOOL GET INFO FROM CMA DDRS
!                  ---------------------------------

      IF(LCMATOOL)      THEN
        CALL SUCMAD1
        CALL SUCMAD2
        CALL DDRCMA
      ENDIF
!*
!-----------------------------------------------------------------------

!        5.       RETURN
!                 ------

      RETURN

 9901 FORMAT('0ERROR IN SUBROUTINE DEFTOOLS')
 9902 FORMAT(///,'***   ***   ***   ***   ***   ***   ***   ***',///)

      END SUBROUTINE DEFTOOLS
