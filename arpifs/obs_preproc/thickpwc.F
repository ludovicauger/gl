      SUBROUTINE THICKPWC(PREPORT,KREPL
     &                  ,KVNO,KTLEN,PTOPP,PBOTP,PSPWC)

!**** SUBROUTINE THICKPWC - LAYER THICKNESS/PWCs

!        D. VASILJEVIC    ECMWF    17/10/1984

!     PURPOSE
!     -------

!        RECALCULATE LAYER THICKNESSES OR PWCS

!**   INTERFACE
!     ---------

!     SUBROUTINE THICKPWC(PREPORT,KREPL ,
!                         KVNO,KTLEN,PTOPP,PBOTP,PSPWC)
!     WHERE: 
!            PREPORT= CMA REPORT
!            KREPL  = CMA REPORT LEN.
!            KVNO   = VARIABLE NUMBER
!            KTLEN  = LEN. OF PREDEFINED LAYER TABLES
!            PTOPP  = TOP PRESSURES TABLE
!            PBOTP  = BOTTOM PRESSURES TABLE
!            PSPWC  = SATURATION PWC OF BACKGROUND

!        THICKPWC IS CALLED BY SUBROUTINE: SATEM (Screening)

!     METHOD
!     ------

!        SINCE SATEM REPORTS DO NOT NECESSARILY REPORT THE THICKNESS
!    AND PWC LAYERS WE WANT TO USE, IT IS DESIRED EITHER TO BREAK THEM
!    UP OR TO SUM THEM UP IN ORDER TO CREATE THE LAYERS WE WANT.
!        FLAG AS REJECTED THOSE LAYERS THAT WON'T BE USED BY 3D-VAR

!     EXTERNALS
!     ---------

!        THINUP   - BREAK UP THICK SATEM LAYERS
!        SUMUP    - SUM UP THIN SATEM LAYERS
!        REFTIM   - REFERENCE TIME. In minutes.
!        CMOCTMAP - MAP CMA OBS./CODE TYPES TO SQ. NO. (COH Lib)
!        CHDEVE2  - SET AN EVENT TO EVENT WORD 2
!        PEREREV  - PERSISTENCE ERROR EVALUATION (COH Lib)
!        FINOEREV - FINAL OBSERVATION ERROR (COH Lib)

!**  MODIFICATIONS
!    -------------
!        Erik Andersson  951205 - Porting this code from COH to IFS
!        Erik Andersson  960222 - PWC Obs error and DZ Persistence Error
!        Heikki Jarvinen 960303 - Setting the events properly
!        Erik Andersson  961022 - Manage SATEM usage through blacklist
!        Erik Andersson  970108 - Prepare for RTOVS

!-----------------------------------------------------------------------


      USE PARDIMO  , ONLY : JPNUMV
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMESQN  ,NCMPPP   ,NCMPRL   ,
     &            NCMFOE   ,NCMOER   ,NCMPER
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMBLN   ,NCMOTP   ,
     &            NCMOCH   ,NCMDAT   ,NCMETM   ,NCMLAT   ,NCMLON   ,
     &            NCDTBP   ,NCDTOC   ,NRETTBP  ,NRETTOC  ,NARETBP  ,
     &            NARETOC
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMANCS  , ONLY : RMDI     ,RADIANS  ,RDEGREES
      USE YOMCST   , ONLY : RD
      USE YOMANA   , ONLY : NANDAT   ,NANTIM
      USE YOMTVRAD , ONLY : OERRDZ   ,OERRPWCREL,ORERPWC
      USE YOMCOCTP , ONLY : NGTHR1   ,NGTHR2

      IMPLICIT LOGICAL(L)

      REAL PREPORT(KREPL)
     & ,PTOPP  (KTLEN)   ,   PBOTP  (KTLEN)
     & ,PSPWC  (KTLEN)

#include "fcobs.h"

!*
!-----------------------------------------------------------------------

!        1.       REDO SATEM THICKNESSES
!                 ----------------------

!*          1.1   BREAK UP REPORTED LAYERS AS THINLY AS POSSIBLE

      CALL THINUP(PREPORT,KREPL,KVNO)

!*          1.2   LOOP OVER CMA REPORT

      ISTART = INTREA(PREPORT(NCMHLN))
      IEND   = INTREA(PREPORT(NCMRLN)) - 1
      ISKIP  = MAX(1,INTREA(PREPORT(NCMBLN)))
      REP_LOOP1: DO JLAY = ISTART,IEND,ISKIP

!*          1.2.1 CHECK VARIABLE NUMBER

        IF(INTREA(PREPORT(JLAY+NCMVNM)).NE.KVNO) CYCLE REP_LOOP1

!*          1.3   CHECK IF PREDEFINED LAYER

        LLPPENT = .FALSE.
        LLRPENT = .FALSE.
        DO JCHECK = 1,KTLEN
          IF(PREPORT(JLAY+NCMPPP).EQ.PTOPP(JCHECK)) THEN
            LLPPENT = .TRUE.
            IF(PREPORT(JLAY+NCMPRL).EQ.PBOTP(JCHECK)) THEN
              LLRPENT = .TRUE.
              CYCLE REP_LOOP1
            ENDIF
          ELSEIF(PREPORT(JLAY+NCMPRL).EQ.PBOTP(JCHECK)) THEN
            LLRPENT = .TRUE.
          ENDIF
        ENDDO

!*          1.3.1 IF PPP AND RPL ENTRIES UNSATISFIED GO FOR NEXT LAYER

        IF(.NOT. LLPPENT.AND..NOT.LLRPENT) CYCLE REP_LOOP1

!*          1.3.2 IF RPL NOT SATISFIED BUT PPP IS GO FOR NEXT LAYER

        IF(LLPPENT.AND..NOT.LLRPENT) CYCLE REP_LOOP1

!*          1.3.3 IF RPL ENTRY SATISFIED BUT PPP IS NOT TRY TO SUM UP

        IF(LLRPENT.AND..NOT.LLPPENT) THEN
          ILAY = JLAY
          CALL SUMUP(PREPORT,KREPL,ILAY,IEND,ISKIP
     &              ,KVNO,KTLEN,PTOPP,PBOTP)
          CYCLE REP_LOOP1
        ENDIF

!*          1.3.4 BOTH ENTRIES SATISFIED BUT NOT PREDEFINED LAYER
!                 SKIP IT

!*          1.4   CLOSE THE LOOP

      ENDDO REP_LOOP1

!*
!-----------------------------------------------------------------------

!        2.       LOOP OVER CMA REPORT AGAIN AND ASSIGN ERRORS
!                 --------------------------------------------

!*          2.0   PRESET

      ZLLIM = 70.0

!*          2.0.2 TIME DIFFERENCE OBS-AN, ZTIMDIF in minutes

      IOBDAT=INTREA(PREPORT(NCMDAT))
      IOBTIM=INTREA(PREPORT(NCMETM))
      CALL REFTIM(IOBDAT,IOBTIM,IREFOBS)
      CALL REFTIM(NANDAT,NANTIM,IREFAN)
      ZTIMDIF=REAL(IREFOBS-IREFAN)

!*          2.0.3 OBERVATION AND CODE TYPES

      ICOBTYP= INTREA(PREPORT(NCMOTP))
      ICCDTYP= IBITS(INTREA(PREPORT(NCMOCH)),NCDTBP ,NCDTOC )

!*          2.0.4 LATITUDE AND LONGITUDE

      ZLAT   = PREPORT(NCMLAT)*RDEGREES
      ZLON   = PREPORT(NCMLON)*RDEGREES

!*          2.0.5 AREA, SUB-OB TYPE

      ICMOCH = INTREA(PREPORT(NCMOCH))
      IAREA  = IBITS(ICMOCH,NARETBP,NARETOC)
      ISOBT  = IBITS(ICMOCH,NRETTBP,NRETTOC)

!*          2.1   LOOP OVER REPORT

      REP_LOOP2: DO JLAY=ISTART,IEND,ISKIP

!*          2.1.1 CHECK VARIABLE NUMBER

        IF(INTREA(PREPORT(JLAY+NCMVNM)).NE.KVNO) CYCLE REP_LOOP2

!*          2.2   CHECK AGAINST PREDEFINED LAYER

        LLFOUND=.FALSE.
        DO JCHECK = 1,KTLEN
          IF(PREPORT(JLAY+NCMPPP).EQ.PTOPP(JCHECK).AND.
     &       PREPORT(JLAY+NCMPRL).EQ.PBOTP(JCHECK)     ) THEN
            LLFOUND=.TRUE.
            ILAY=JCHECK
            EXIT
          ENDIF
        ENDDO

!*          2.3   NOT ANALYSIS LAYER, SET AN EVENT TO EVENT WORD 2

        IF(.NOT.LLFOUND) THEN
          ISQNO = INTREA(PREPORT(JLAY+NCMESQN))
          IEVNO = 1
          CALL CHDEVE2(PREPORT(1),KREPL,ISQNO,IEVNO)
          CYCLE REP_LOOP2
        ENDIF

!*          2.4   ANALYSIS LAYER, GET PERSISTENCE, OBSERVATION AND
!                 FINAL ERRORS

        ZPPP  = PREPORT(JLAY+NCMPPP)
        ZPPRL = PREPORT(JLAY+NCMPRL)

!*          2.4.1 PERSISTENCE ERROR FOR DZ, NONE FOR PWC.
!*                PEREREV gives T-PerErr. Convert to DZ.

        ZPERR = RMDI
        IF(KVNO.EQ.NVNUMB(  4)) THEN
          ZWEIGHT=1.
          ZLAT20=20.
          ZP700=70000.
          ZP250=25000.
          ZREDPERR=6.
          ZMINPHOU=60.
          CALL PEREREV(NVNUMB(  8),ZPPP,ZPPRL,
     &                 ICOBTYP,ICCDTYP,ZLAT,ZLON,ZTIMDIF,
     &                 ZWEIGHT,
     &                 NULOUT,NVNUMB,JPNUMV,ZLAT20,ZP700,ZP250,
     &                 ZREDPERR,ZMINPHOU,RADIANS,RMDI,
     &                 ZPERRT)
          ZPERR=ZPERRT*LOG(ZPPRL/ZPPP)*RD
        ENDIF

!*          2.4.2 OBSERVATION ERROR

        ZOERR = RMDI
        IF(KVNO.EQ.NVNUMB(  4)) THEN
          IF(ZLAT.GE.ZLLIM .AND.
     &      (ICCDTYP.EQ.NGTHR1 .OR. ICCDTYP.EQ.NGTHR2) ) THEN
            ZOERR=OERRDZ(ILAY,ISOBT+3)
          ELSE
            ZOERR=OERRDZ(ILAY,ISOBT)
          ENDIF
        ELSE
          ZOERRP=OERRPWCREL*PSPWC(ILAY)
          ZOERR=SQRT(ZOERRP*ZOERRP + ORERPWC*ORERPWC)
        ENDIF

!*          2.4.3 FINAL ERROR

        ZFERR = RMDI
        CALL FINOEREV(ZPERR,ZOERR,RMDI,ZFERR)

!*          2.4.4 SET ERRORS INTO CMA

        PREPORT(JLAY+NCMOER) = ZOERR
        PREPORT(JLAY+NCMPER) = ZPERR
        PREPORT(JLAY+NCMFOE) = ZFERR

!*          2.9   CLOSE THE LOOP

      ENDDO REP_LOOP2
!*
!-----------------------------------------------------------------------

!        3.       RETURN


      RETURN
      END SUBROUTINE THICKPWC
