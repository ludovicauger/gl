      SUBROUTINE GETPWC(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
     &                  KFLPOS,KSBPOS,
     &                  KN,PVALUES,KDIM1,KDIM2,
     &                  LDQC,LDBIAS,KOFFSET,
     &                  PPWC,KPWCFLG,LDBIASCVT)

!**** SUBROUTINE GETPWC - GET PWC AND ITS FLAG

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        GET PWC AND ITS FLAG BUFR REPORT

!**   INTERFACE
!     ---------

!        CALL GETPWC(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
!                    KFLPOS,KSBPOS,
!                    KN,PVALUES,KDIM1,KDIM2,
!                    LDQC,LDBIAS,KOFFSET,
!                    PPWC,KPWCFLG,LDBIASCVT)
!     WHERE:
!            KBOBTYP  = BUFR OBS. TYPE
!            KBCDTYP  = BUFR CODE TYPE
!            KBOTSQNO = BUFR OBS. TYPE SQ. NO.
!            KFLPOS   = FLAG POS. ARRAY
!            KSBPOS   = SUB. VALUES POS. ARRAY
!            KN       = BUFR REPORT SQ. NO.  
!            KBCDSQNO = BUFR CODE TYPE SQ. NO.
!            PVALUES  = EXPANDED VALUES
!            KDIM1    = DIMENSION 1
!            KDIM2    = DIMENSION 2
!            LDQC     = QC INDICATOR
!            LDBIAS   = BIAS CORRECTION INDICATOR
!            KOFFSET  = LOOKUP TABLE OFFSET
!            PPWC     = PWC
!            KPWCFLG  = PWC FLAG
!            LDBIASCVT= BIAS CORRECTED VALUE TAKEN

!        GETPWC IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        THE OBSERVED PWC AND ITS FLAG ARE FOUND FROM BUFR REPORT.

!     EXTERNALS
!     ---------

!        ENDRUN   - ABORT
!        GETVLFL  - GET VALUE/FLAG  

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE COMBUFR  , ONLY : NBPWCPOS
      USE YOMBOCTP , ONLY : NBOTLSUR ,NBOTSSUR ,NBOTUPAS ,NBOTSATS ,
     &            NBOTAIRE ,NBOTSATO ,NBOTERS1 ,NBOTPAOB
      USE YOMNUMC  , ONLY : NMDI     ,RADIANS  ,RTT      ,R2ES     ,
     &            R3LES    ,R3IES    ,R4LES    ,R4IES    ,RTWAT    ,
     &            RTICE    ,RMDI     ,EPSMAC
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
      REAL
     & PVALUES(KDIM1,KDIM2) 

!-----------------------------------------------------------------------

      INTEGER
     & KFLPOS (KDIM1,KDIM2)     ,     KSBPOS (KDIM1,KDIM2)

!-----------------------------------------------------------------------

#include "stmfun.h"
!*

!        0.             PRESET
!                       ------

      IPWC   =  NBPWCPOS(KBCDSQNO,KBOTSQNO)
      IF(IPWC .NE.NMDI)       THEN
        IPWC    = IPWC  + KOFFSET
      ELSE  
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETPWC'')')
        WRITE(NOUT,'('' PWC POS. NOT DEFINED'')')
        WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)') KBOBTYP
        WRITE(NOUT,'('' BUFR SUBTYPE  :'',I10)') KBCDTYP
        CALL ENDRUN  
      ENDIF

      ZPWC    = RMDI
      IPWCFLG =    0
!*
!-----------------------------------------------------------------------

!        1.             LAND SURFACE
!                       ------------

      IF(KBOBTYP.EQ.NBOTLSUR)                THEN
!*
!-----------------------------------------------------------------------

!        2.             AIREPS
!                       ------

      ELSEIF(KBOBTYP.EQ.NBOTAIRE)           THEN
!*
!-----------------------------------------------------------------------

!        3.             SATOBS
!                       ------

      ELSEIF(KBOBTYP.EQ.NBOTSATO)               THEN
!*
!-----------------------------------------------------------------------

!        4.             UPPERAIR SOUND.
!                       ---------------

      ELSEIF(KBOBTYP.EQ.NBOTUPAS)               THEN
!*
!-----------------------------------------------------------------------

!        5.             SATELLITE SOUND.
!                       ----------------

      ELSEIF(KBOBTYP.EQ.NBOTSATS)               THEN

!*          5.1         PWC

        CALL GETVLFL(KFLPOS,KSBPOS,
     &   KN,PVALUES,KDIM1,KDIM2,
     &   LDQC,LDBIAS,
     &   IPWC  ,
     &   ZPWC  ,IPWCFLG,LDBIASCVT)
        PPWC    = ZPWC
        KPWCFLG = IPWCFLG
!*
!-----------------------------------------------------------------------

!        6.             SEA SURFACE
!                       -----------

      ELSEIF(KBOBTYP.EQ.NBOTSSUR)               THEN
!*
!-----------------------------------------------------------------------

!        7.             PAOB
!                       ----

      ELSEIF(KBOBTYP.EQ.NBOTPAOB)               THEN
!*
!-----------------------------------------------------------------------

!        8.             SCATTEROMETAR
!                       -------------

      ELSEIF(KBOBTYP.EQ.NBOTERS1)               THEN
!*
!-----------------------------------------------------------------------

!        9.             UNKNOWN BUFR OBS. TYPE
!                       ----------------------

      ELSE
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETPWC'')')
        WRITE(NOUT,'('' UNKNOWN BUFR OBS. TYPE:'',I10)') KBOBTYP
        CALL ENDRUN  
      ENDIF
!*
!-----------------------------------------------------------------------

!        10.            RETURN
!                       ------

      RETURN
      END SUBROUTINE GETPWC
