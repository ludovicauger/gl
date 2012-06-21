      SUBROUTINE GETDEWP(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
     &                   KFLPOS,KSBPOS,
     &                   KN,PVALUES,KDIM1,KDIM2,
     &                   LDQC,LDBIAS,KOFFSET,
     &                   PDEWP,KDPFLG,LDBIASCVT)

!**** SUBROUTINE GETDEWP - GET DEW POINT AND ITS FLAG

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        GET DEW POINT AND ITS FLAG FROM BUFR REPORT

!**   INTERFACE
!     ---------

!        CALL GETDEWP(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
!                     KFLPOS,KSBPOS,
!                     KN,PVALUES,KDIM1,KDIM2,
!                     LDQC,LDBIAS,KOFFSET,
!                     PDEWP,KDPFLG,LDBIASCVT)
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
!            LDBIAS   = BIAS CORRECTION INDICATOR
!            KOFFSET  = LOOKUP TABLE OFFSET
!            PDEWP    = DEW POINT
!            KDPFLG   = DEW POINT FLAG
!            LDBIASCVT= DEW POINT FLAG

!        GETDEWP IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        THE OBSERVED DEW POINT AND ITS FLAG ARE FOUND FROM BUFR
!     REPORT.

!     EXTERNALS
!     ---------

!        ENDRUN   - ABORT
!        GETVLFL  - GET VALUE/FLAG

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE COMBUFR  , ONLY : NBDEWPOS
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

      IDEWP  =  NBDEWPOS(KBCDSQNO,KBOTSQNO)
      IF(IDEWP.NE.NMDI)                      THEN
        IDEWP  =  IDEWP + KOFFSET
      ELSE
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETDEWP'')')
        WRITE(NOUT,'('' DEW POINT NOT DEFINED'')')
        WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)') KBOBTYP
        WRITE(NOUT,'('' BUFR SUBTYPE  :'',I10)') KBCDTYP
        CALL ENDRUN  
      ENDIF

      ZDEWP  = RMDI
      IDPFLG =    0
!*
!-----------------------------------------------------------------------

!        1.             LAND SURFACE
!                       ------------

      IF(KBOBTYP.EQ.NBOTLSUR)                THEN

!*          1.1         DEW POINT

        CALL GETVLFL(KFLPOS,KSBPOS,
     &   KN,PVALUES,KDIM1,KDIM2,
     &   LDQC,LDBIAS,
     &   IDEWP ,
     &   ZDEWP ,IDPFLG,LDBIASCVT)
        PDEWP  = ZDEWP
        KDPFLG = IDPFLG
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

!*          4.1         DEW POINT

        CALL GETVLFL(KFLPOS,KSBPOS,
     &   KN,PVALUES,KDIM1,KDIM2,
     &   LDQC,LDBIAS,
     &   IDEWP ,
     &   ZDEWP ,IDPFLG,LDBIASCVT)
        PDEWP  = ZDEWP
        KDPFLG = IDPFLG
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

!*          6.1         DEW POINT

        CALL GETVLFL(KFLPOS,KSBPOS,
     &   KN,PVALUES,KDIM1,KDIM2,
     &   LDQC,LDBIAS,
     &   IDEWP ,
     &   ZDEWP ,IDPFLG,LDBIASCVT)
        PDEWP  = ZDEWP
        KDPFLG = IDPFLG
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
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETDEWP'')')
        WRITE(NOUT,'('' UNKNOWN BUFR OBS. TYPE:'',I10)') KBOBTYP
        CALL ENDRUN
      ENDIF
!*
!-----------------------------------------------------------------------

!        10.            RETURN
!                       ------

      RETURN
      END SUBROUTINE GETDEWP
