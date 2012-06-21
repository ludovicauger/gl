      SUBROUTINE GETSHPDS(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
     &                    KFLPOS,KSBPOS,
     &                    KN,PVALUES,KDIM1,KDIM2,
     &                    LDQC,LDBIAS,KOFFSET,
     &                    PSDIR,PSSPD,
     &                    KSDIFLG,KSSPFLG,
     &                    LDBIASCVT)

!**** SUBROUTINE GETSHPDS - GET SHIP DIRECTION/SPEED AND THEIR FLAGS

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        GET SHIP DIRECTION/SPEED AND THEIR FLAGS FROM BUFR REPORT

!**   INTERFACE
!     ---------

!        CALL GETSHPDS(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
!                      KFLPOS,KSBPOS,
!                      KN,PVALUES,KDIM1,KDIM2,
!                      LDQC,LDBIAS,KOFFSET,
!                      PSDIR,PSSPD,
!                      KSDIFLG,KSSPFLG,
!                      LDBIASCVT)
!     WHERE:
!            KBOBTYP = BUFR OBS. TYPE
!            KBCDTYP = BUFR CODE TYPE
!            KBOTSQNO= BUFR OBS. TYPE SQ. NO.
!            KBCDSQNO= BUFR SUBTYPE SQ. NO.
!            KFLPOS  = FLAG POSITION ARRAY
!            KN      = BUFR REPORT SQ. NO.  
!            KBCDSQNO= BUFR CODE TYPE SQ. NO.
!            PVALUES = EXPANDED VALUES
!            KDIM1   = DIMENSION 1
!            KDIM2   = DIMENSION 2
!            LDQC    = QC INDICATOR
!            KOFFSET = LOOKUP TABLE OFFSET
!            PSDIR   = SHIP DIRECTION
!            PSSPD   = SHIP SPEED
!            KSDIFLG = SHIP DIRECTION FLAG
!            KSSPFLG = SHIP SPEED FLAG
!            LDBIASCVT= BIAS CORRECTED VALUE TAKEN SWITCH

!        GETSHPDS IS CALLED BY SUBROUTINE

!     METHOD
!     ------

!        THE OBSERVED SHIP DIRECTION/SPEED AND THEIR FLAGS ARE FOUND
!     FROM BUFR REPORT.


!     EXTERNALS
!     ---------

!        ENDRUN   - ABORT
!        GETVLFL  - GET VALUE/FLAG

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE COMBUFR  , ONLY : NBSDIPOS ,NBSSPPOS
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

      ISDIR = NBSDIPOS(KBCDSQNO         )
      ISSPD = NBSSPPOS(KBCDSQNO         )
      IF(ISDIR.EQ.NMDI.OR.ISSPD.EQ.NMDI)   THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETSHPDS'')')
        WRITE(NOUT,'('' SHIP DIRECTION/SPEED NOT DEFINED'')')
        WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)') KBOBTYP
        WRITE(NOUT,'('' BUFR SUBTYPE  :'',I10)') KBCDTYP
        CALL ENDRUN  
      ELSE
        ISDIR = ISDIR + KOFFSET  
        ISSPD = ISSPD + KOFFSET  
      ENDIF

      ZSDIR   = RMDI
      ISDIFLG =    0
      ZSSPD   = RMDI
      ISSPFLG =    0
!*
!-----------------------------------------------------------------------

!        1.             LAND SURFACE (THERE IS NO INFO.)
!                       --------------------------------

      IF(KBOBTYP.EQ.NBOTLSUR)                THEN
!*
!-----------------------------------------------------------------------

!        2.             AIREPS (THERE IS NO INFO.)
!                       --------------------------

      ELSEIF(KBOBTYP.EQ.NBOTAIRE)           THEN
!*
!-----------------------------------------------------------------------

!        3.             SATOBS (THERE IS NO INFO.)
!                       --------------------------

      ELSEIF(KBOBTYP.EQ.NBOTSATO)               THEN
!*
!-----------------------------------------------------------------------

!        4.             UPPERAIR SOUND. (THERE IS NO INFO.)
!                       -----------------------------------

      ELSEIF(KBOBTYP.EQ.NBOTUPAS)               THEN
!*
!-----------------------------------------------------------------------

!        5.             SATELLITE SOUND. (THERE IS NO INFO.)
!                       ------------------------------------

      ELSEIF(KBOBTYP.EQ.NBOTSATS)               THEN
!*
!-----------------------------------------------------------------------

!        6.             SEA SURFACE
!                       -----------

      ELSEIF(KBOBTYP.EQ.NBOTSSUR)               THEN

!*          6.1         SHIP DIRECTION

        CALL GETVLFL(KFLPOS,KSBPOS,
     &   KN,PVALUES,KDIM1,KDIM2,
     &   LDQC,LDBIAS,
     &   ISDIR ,
     &   ZSDIR ,ISDIFLG,LBIASCVT)
        PSDIR   = ZSDIR
        KSDIFLG = ISDIFLG

!*          6.2         SHIP DIRECTION

        CALL GETVLFL(KFLPOS,KSBPOS,
     &   KN,PVALUES,KDIM1,KDIM2,
     &   LDQC,LDBIAS,
     &   ISSPD ,
     &   ZSSPD ,ISSPFLG,LBIASCVT)
        PSSPD   = ZSSPD
        KSSPFLG = ISSPFLG
!*
!-----------------------------------------------------------------------

!        7.             PAOB (THERE IS NO INFO.)
!                       ------------------------

      ELSEIF(KBOBTYP.EQ.NBOTPAOB)               THEN
!*
!-----------------------------------------------------------------------

!        8.             SCATTEROMETAR (THERE IS NO INFO.)
!                       ---------------------------------

      ELSEIF(KBOBTYP.EQ.NBOTERS1)               THEN
!*
!-----------------------------------------------------------------------

!        9.             UNKNOWN BUFR OBS. TYPE
!                       ----------------------

      ELSE
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETSHPDS'')')
        WRITE(NOUT,'('' UNKNOWN BUFR OBS. TYPE:'',I10)') KBOBTYP
        CALL ENDRUN
      ENDIF
!*
!-----------------------------------------------------------------------

!        10.            RETURN
!                       ------

      RETURN
      END SUBROUTINE GETSHPDS
