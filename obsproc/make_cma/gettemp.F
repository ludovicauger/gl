      SUBROUTINE GETTEMP(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
     &                   KFLPOS,KSBPOS,
     &                   KN,PVALUES,KDIM1,KDIM2,
     &                   LDQC,LDBIAS,KOFFSET,
     &                   PTEMP,KTMFLG,LDBIASCVT)

!**** SUBROUTINE GETTEMP - GET TEMPERATURE AND ITS FLAG

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        GET TEMPERATURE AND ITS FLAG BUFR REPORT

!**   INTERFACE
!     ---------

!        CALL GETTEMP(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
!                     KFLPOS,KSBPOS,
!                     KN,PVALUES,KDIM1,KDIM2,
!                     LDQC,LDBIAS,KOFFSET,
!                     PTEMP,KTMFLG,LDBIASCVT)
!     WHERE:
!            KBOBTYP = BUFR OBS. TYPE
!            KBCDTYP = BUFR CODE TYPE
!            KBOTSQNO= BUFR OBS. TYPE SQ. NO.
!            KFLPOS  = FLAG POS. ARRAY
!            KSBPOS  = SUB. VALUES POS. ARRAY
!            KN      = BUFR REPORT SQ. NO.  
!            KBCDSQNO= BUFR CODE TYPE SQ. NO.
!            PVALUES = EXPANDED VALUES
!            KDIM1   = DIMENSION 1
!            KDIM2   = DIMENSION 2
!            LDQC    = QC INDICATOR
!            LDBIAS  = BIAS CORRECTION INDICATOR
!            KOFFSET = LOOKUP TABLE OFFSET
!            PTEMP   = TEMPERATURE
!            KTMFLG  = TEMPERATURE FLAG
!            LDBIASCVT= BIAS CORRECTED VALUE TAKEN SWITCH

!        GETTEMP IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        THE OBSERVED TEMPERATURE AND ITS FLAG ARE FOUND FROM BUFR
!     REPORT.

!     EXTERNALS
!     ---------

!        ENDRUN   - ABORT
!        GETVLFL  - GET VALUE/FLAG

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE COMBUFR  , ONLY : NBTEMPOS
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

      ITEMP  =  NBTEMPOS(KBCDSQNO,KBOTSQNO)
      IF(ITEMP.NE.NMDI)       THEN
        ITEMP   = ITEMP + KOFFSET
      ELSE  
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETTEMP'')')
        WRITE(NOUT,'('' TEMPERATURE POS. NOT DEFINED'')')
        WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)') KBOBTYP
        WRITE(NOUT,'('' BUFR SUBTYPE  :'',I10)') KBCDTYP
        CALL ENDRUN  
      ENDIF

      ZTEMP  = RMDI
      ITMFLG =    0
!*
!-----------------------------------------------------------------------

!        1.             LAND SURFACE
!                       ------------

      IF(KBOBTYP.EQ.NBOTLSUR)                THEN

!*          1.1         AIR TEMPERATURE

        CALL GETVLFL(KFLPOS,KSBPOS,
     &   KN,PVALUES,KDIM1,KDIM2,
     &   LDQC,LDBIAS,
     &   ITEMP ,
     &   ZTEMP ,ITMFLG,LDBIASCVT)
        PTEMP  = ZTEMP
        KTMFLG = ITMFLG
!*
!-----------------------------------------------------------------------

!        2.             AIREPS
!                       ------

      ELSEIF(KBOBTYP.EQ.NBOTAIRE)           THEN

!*          2.1         AIR TEMPERATURE

        CALL GETVLFL(KFLPOS,KSBPOS,
     &   KN,PVALUES,KDIM1,KDIM2,
     &   LDQC,LDBIAS,
     &   ITEMP ,
     &   ZTEMP ,ITMFLG,LDBIASCVT)
        PTEMP  = ZTEMP
        KTMFLG = ITMFLG
!*
!-----------------------------------------------------------------------

!        3.             SATOBS
!                       ------

      ELSEIF(KBOBTYP.EQ.NBOTSATO)               THEN

!*          3.1         AIR TEMPERATURE

        CALL GETVLFL(KFLPOS,KSBPOS,
     &   KN,PVALUES,KDIM1,KDIM2,
     &   LDQC,LDBIAS,
     &   ITEMP ,
     &   ZTEMP ,ITMFLG,LDBIASCVT)
        PTEMP  = ZTEMP
        KTMFLG = ITMFLG
!*
!-----------------------------------------------------------------------

!        4.             UPPERAIR SOUND.
!                       ---------------

      ELSEIF(KBOBTYP.EQ.NBOTUPAS)               THEN

!*          4.1         AIR TEMPERATURE

        CALL GETVLFL(KFLPOS,KSBPOS,
     &   KN,PVALUES,KDIM1,KDIM2,
     &   LDQC,LDBIAS,
     &   ITEMP ,
     &   ZTEMP ,ITMFLG,LDBIASCVT)
        PTEMP  = ZTEMP
        KTMFLG = ITMFLG
!*
!-----------------------------------------------------------------------

!        5.             SATELLITE SOUND.
!                       ----------------

      ELSEIF(KBOBTYP.EQ.NBOTSATS)               THEN

!*          5.1         VIRTUAL TEMPERATURE

        CALL GETVLFL(KFLPOS,KSBPOS,
     &   KN,PVALUES,KDIM1,KDIM2,
     &   LDQC,LDBIAS,
     &   ITEMP ,
     &   ZTEMP ,ITMFLG,LDBIASCVT)
        PTEMP  = ZTEMP
        KTMFLG = ITMFLG
!*
!-----------------------------------------------------------------------

!        6.             SEA SURFACE
!                       -----------

      ELSEIF(KBOBTYP.EQ.NBOTSSUR)               THEN

!*          6.1         AIR TEMPERATURE

        CALL GETVLFL(KFLPOS,KSBPOS,
     &   KN,PVALUES,KDIM1,KDIM2,
     &   LDQC,LDBIAS,
     &   ITEMP ,
     &   ZTEMP ,ITMFLG,LDBIASCVT)
        PTEMP  = ZTEMP
        KTMFLG = ITMFLG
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
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETTEMP'')')
        WRITE(NOUT,'('' UNKNOWN BUFR OBS. TYPE:'',I10)') KBOBTYP
        CALL ENDRUN  
      ENDIF
!*
!-----------------------------------------------------------------------

!        10.            RETURN
!                       ------

      RETURN
      END SUBROUTINE GETTEMP
