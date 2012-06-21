      SUBROUTINE GETRADI(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
     &                   KFLPOS,KSBPOS,
     &                   KN,PVALUES,KDIM1,KDIM2,
     &                   LDQC,LDBIAS,KOFFSET,
     &                   PRADI,KRADFLG,LDBIASCVT)

!**** SUBROUTINE GETRADI - GET RADIANCE AND ITS FLAG

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        GET RADIANCE AND ITS FLAG BUFR REPORT

!**   INTERFACE
!     ---------

!        CALL GETRADI(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
!                     KFLPOS,KSBPOS,
!                     KN,PVALUES,KDIM1,KDIM2,
!                     LDQC,LDBIAS,KOFFSET,
!                     PRADI,KRADFLG,LDBIASCVT)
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
!            PRADI    = RADIANCE
!            KRADFLG  = RADIANCE FLAG
!            LDBIASCVT= BIAS CORRECTED VALUE TAKEN

!        GETRADI IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        THE OBSERVED RADIANCE AND ITS FLAG ARE FOUND FROM BUFR REPORT.

!     EXTERNALS
!     ---------

!        ENDRUN   - ABORT
!        GETVLFL  - GET VALUE/FLAG

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE COMBUFR  , ONLY : NBRADPOS
      USE YOMBOCTP , ONLY : NBOTLSUR ,NBOTSSUR ,NBOTUPAS ,NBOTSATS ,
     &            NBSSTHT1 ,NBSSTHT2 ,NBSSTHT3 ,NBSSTHT4 ,NBOTAIRE ,
     &            NBOTSATO ,NBOTERS1 ,NBERST03 ,NBOTPAOB ,NBSSTHT5 ,
     &            NBSSSTTR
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

      IRAD   =  NBRADPOS(KBCDSQNO,KBOTSQNO)
      IF(IRAD .NE.NMDI)       THEN
        IRAD    = IRAD  + KOFFSET
      ELSE  
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETRADI'')')
        WRITE(NOUT,'('' RADIANCE POS. NOT DEFINED'')')
        WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)') KBOBTYP
        WRITE(NOUT,'('' BUFR SUBTYPE  :'',I10)') KBCDTYP
        CALL ENDRUN  
      ENDIF

      ZRADI   = RMDI
      IRADFLG =    0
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
        IF(KBCDTYP.EQ.NBSSTHT1.OR.
     &   KBCDTYP.EQ.NBSSTHT2.OR.
     &   KBCDTYP.EQ.NBSSTHT3.OR.
     &   KBCDTYP.EQ.NBSSTHT4.OR.
     &   KBCDTYP.EQ.NBSSTHT5.OR.
     &   KBCDTYP.EQ.NBSSSTTR    )               THEN

!*          5.1         RADIANCE

          CALL GETVLFL(KFLPOS,KSBPOS,
     &     KN,PVALUES,KDIM1,KDIM2,
     &     LDQC,LDBIAS,
     &     IRAD  ,
     &     ZRADI ,IRADFLG,LDBIASCVT)
          PRADI   = ZRADI
          KRADFLG = IRADFLG
        ENDIF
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

!*          8.1         SSMI

        IF(KBCDTYP.EQ.NBERST03)                 THEN
          CALL GETVLFL(KFLPOS,KSBPOS,
     &     KN,PVALUES,KDIM1,KDIM2,
     &     LDQC,LDBIAS,
     &     IRAD  ,
     &     ZRADI ,IRADFLG,LDBIASCVT)
          PRADI   = ZRADI
          KRADFLG = IRADFLG
        ENDIF
!*
!-----------------------------------------------------------------------

!        9.             UNKNOWN BUFR OBS. TYPE
!                       ----------------------

      ELSE
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETRADI'')')
        WRITE(NOUT,'('' UNKNOWN BUFR OBS. TYPE:'',I10)') KBOBTYP
        CALL ENDRUN  
      ENDIF
!*
!-----------------------------------------------------------------------

!        10.            RETURN
!                       ------

      RETURN
      END SUBROUTINE GETRADI
