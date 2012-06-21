      SUBROUTINE GETPREST(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
     &                    KFLPOS,KSBPOS,
     &                    KN,PVALUES,KDIM1,KDIM2,
     &                    LDQC,LDBIAS,KOFFSET,
     &                    PPREST,KPTFLG,LDBIASCVT)

!**** SUBROUTINE GETPREST - GET PRESSURE TENDENCY AND ITS FLAG

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        GET PRESSURE TENDENCY AND ITS FLAG FROM BUFR REPORT

!**   INTERFACE
!     ---------

!        CALL GETPREST(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
!                      KFLPOS,KSBPOS,
!                      KN,PVALUES,KDIM1,KDIM2,
!                      LDQC,LDBIAS,KOFFSET,
!                      PPREST,KPTFLG,LDBIASCVT)
!     WHERE:
!            KBOBTYP  = BUFR OBS. TYPE
!            KBCDTYP  = BUFR CODE TYPE
!            KBOTSQNO = BUFR OBS. TYPE SQ. NO.
!            KBCDSQNO = BUFR SUBTYPE SQ. NO.
!            KFLPOS   = FLAG POSITION ARRAY  
!            KSBPOS   = SUB. VALUES POSITION ARRAY  
!            KN       = BUFR REPORT SQ. NO.  
!            KBCDSQNO = BUFR CODE TYPE SQ. NO.
!            PVALUES  = EXPANDED VALUES
!            KDIM1    = DIMENSION 1
!            KDIM2    = DIMENSION 2
!            LDQC     = QC PRESENT
!            LDBIAS   = BIAS CORRECTION PRESENT
!            KOFFSET  = LOOKUP TABLE OFFSET
!            PPREST   = PRESSURE TENDENCY
!            KPTFLG   = PRESSURE TENDENCY FLAG
!            LDBIASCVT= BIAS CORRECTED VALUE TAKEN

!        GETPREST IS CALLED BY SUBROUTINE

!     METHOD
!     ------

!        THE OBSERVED PRESSURE TENDENCY AND ITS FLAG ARE FOUND FROM
!     BUFR REPORT.


!     EXTERNALS
!     ---------

!        ENDRUN   - ABORT
!        GETVLFL  - GET VALUE/FLAG

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE COMBUFR  , ONLY : NBPRTPOS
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

      IPREST = NBPRTPOS(KBCDSQNO,KBOTSQNO)
      IF(IPREST.NE.NMDI)       THEN
        IPREST  = IPREST + KOFFSET
      ELSE
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETPREST'')')
        WRITE(NOUT,'('' PRESSURE TENDENCY NOT DEFINED'')')
        WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)') KBOBTYP
        WRITE(NOUT,'('' BUFR SUBTYPE  :'',I10)') KBCDTYP
        CALL ENDRUN  
      ENDIF

      ZPREST = RMDI
      IPTFLG =    0
!*
!-----------------------------------------------------------------------

!        1.             LAND SURFACE
!                       ------------

      IF(KBOBTYP.EQ.NBOTLSUR)                THEN

!*          1.1          PRESSURE TENDENCY

        CALL GETVLFL(KFLPOS,KSBPOS,
     &   KN,PVALUES,KDIM1,KDIM2,
     &   LDQC,LDBIAS,
     &   IPREST,
     &   ZPREST,IPTFLG,LDBIASCVT)
        PPREST = ZPREST
        KPTFLG = IPTFLG
!*
!-----------------------------------------------------------------------

!        2.             AIREPS (THERE IS NO PRESSURE TENDENCY)
!                       --------------------------------------

      ELSEIF(KBOBTYP.EQ.NBOTAIRE)           THEN
!*
!-----------------------------------------------------------------------

!        3.             SATOBS (THERE IS NO PRESSURE TENDENCY)
!                       --------------------------------------

      ELSEIF(KBOBTYP.EQ.NBOTSATO)               THEN
!*
!-----------------------------------------------------------------------

!        4.             UPPERAIR SOUND. (THERE IS NO PRESSURE TENDENCY)
!                       -----------------------------------------------

      ELSEIF(KBOBTYP.EQ.NBOTUPAS)               THEN
!*
!-----------------------------------------------------------------------

!        5.             SATELLITE SOUND. (THERE IS NO PRESSURE TENDENCY)
!                       ------------------------------------------------

      ELSEIF(KBOBTYP.EQ.NBOTSATS)               THEN
!*
!-----------------------------------------------------------------------

!        6.             SEA SURFACE
!                       -----------

      ELSEIF(KBOBTYP.EQ.NBOTSSUR)               THEN

!*          6.1          PRESSURE TENDENCY

        CALL GETVLFL(KFLPOS,KSBPOS,
     &   KN,PVALUES,KDIM1,KDIM2,
     &   LDQC,LDBIAS,
     &   IPREST,
     &   ZPREST,IPTFLG,LDBIASCVT)
        PPREST = ZPREST
        KPTFLG = IPTFLG
!*
!-----------------------------------------------------------------------

!        7.             PAOB (THERE IS NO PRESSURE TENDENCY)
!                       ------------------------------------

      ELSEIF(KBOBTYP.EQ.NBOTPAOB)               THEN
!*
!-----------------------------------------------------------------------

!        8.             SCATTEROMETAR (THERE IS NO PRESSURE TENDENCY)
!                       ---------------------------------------------

      ELSEIF(KBOBTYP.EQ.NBOTERS1)               THEN
!*
!-----------------------------------------------------------------------

!        9.             UNKNOWN BUFR OBS. TYPE
!                       ----------------------

      ELSE
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETPREST'')')
        WRITE(NOUT,'('' UNKNOWN BUFR OBS. TYPE:'',I10)') KBOBTYP
        CALL ENDRUN
      ENDIF
!*
!-----------------------------------------------------------------------

!        10.            RETURN
!                       ------

      RETURN
      END SUBROUTINE GETPREST
