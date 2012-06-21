      SUBROUTINE GETHEIG(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
     &                   KFLPOS,KSBPOS,
     &                   KN,PVALUES,KDIM1,KDIM2,
     &                   LDQC,LDBIAS,KOFFSET,
     &                   PHEIG,KHEFLG,LDBIASCVT)

!**** SUBROUTINE GETHEIG - GET HEIGHT AND ITS FLAG

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        GET HEIGHT AND ITS FLAG BUFR REPORT

!**   INTERFACE
!     ---------

!        CALL GETHEIG(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
!                     KFLPOS,KSBPOS,
!                     KN,PVALUES,KDIM1,KDIM2,
!                     LDQC,LDBIAS,KOFFSET,
!                     PHEIG,KHEFLG,LDBIASCVT)
!     WHERE:
!            KBOBTYP  = BUFR OBS. TYPE
!            KBCDTYP  = BUFR CODE TYPE
!            KBOTSQNO = BUFR OBS. TYPE SQ. NO.
!            KFLPOS   = FLAG POS.
!            KSBPOS   = SUB. VALUES POS.
!            KN       = BUFR REPORT SQ. NO.  
!            KBCDSQNO = BUFR CODE TYPE SQ. NO.
!            PVALUES  = EXPANDED VALUES
!            KDIM1    = DIMENSION 1
!            KDIM2    = DIMENSION 2
!            LDQC     = QC INDICATOR
!            LDBIAS   = BIAS CORRECTION IND.
!            KOFFSET  = LOOKUP TABLE OFFSET
!            PHEIG    = HEIGHT
!            KHEFLG   = HEIGHT FLAG
!            LDBIASCVT= HEIGHT FLAG

!        GETHEIG IS CALLED BY SUBROUTINE

!     METHOD
!     ------

!        THE OBSERVED HEIGHT AND ITS FLAG ARE FOUND FROM BUFR REPORT.

!     EXTERNALS
!     ---------

!        ENDRUN   - ABORT
!        GETVLFL  - GET VALUE/FLAG

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE COMBUFR  , ONLY : NBHAIPOS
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
     & KFLPOS (KDIM1,KDIM2)     ,    KSBPOS (KDIM1,KDIM2)

!-----------------------------------------------------------------------

#include "stmfun.h"
!*

!        0.             PRESET
!                       ------

      IHEIP  =  NBHAIPOS(KBCDSQNO,KBOTSQNO)
      IF(IHEIP.NE.NMDI)       THEN
        IHEIP   = IHEIP + KOFFSET
      ELSE  
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETHEIG'')')
        WRITE(NOUT,'('' HEIGHT POS. NOT DEFINED'')')
        WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)') KBOBTYP
        WRITE(NOUT,'('' BUFR SUBTYPE  :'',I10)') KBCDTYP
        CALL ENDRUN  
      ENDIF

      ZHEIG  = RMDI
      IHEFLG =    0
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

!*          4.1         HEIGHT

        CALL GETVLFL(KFLPOS,KSBPOS,
     &   KN,PVALUES,KDIM1,KDIM2,
     &   LDQC,LDBIAS,
     &   IHEIP ,
     &   ZHEIG ,IHEFLG,LDBIASCVT)
        PHEIG  = ZHEIG
        KHEFLG = IHEFLG
!*
!-----------------------------------------------------------------------

!        5.             SATELLITE SOUND.
!                       ----------------

      ELSEIF(KBOBTYP.EQ.NBOTSATS)               THEN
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
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETHEIG'')')
        WRITE(NOUT,'('' UNKNOWN BUFR OBS. TYPE:'',I10)') KBOBTYP
        CALL ENDRUN
      ENDIF
!*
!-----------------------------------------------------------------------

!        10.            RETURN
!                       ------

      RETURN
      END SUBROUTINE GETHEIG
