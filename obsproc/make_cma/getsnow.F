      SUBROUTINE GETSNOW(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
     &                   KFLPOS,KSBPOS,
     &                   KN,PVALUES,KDIM1,KDIM2,
     &                   LDQC,LDBIAS,KOFFSET,
     &                   PSNOW,KSNFLG,LDBIASCVT)

!**** SUBROUTINE GETSNOW - GET SNOW AND ITS FLAG

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        GET SNOW AND ITS FLAG BUFR REPORT

!**   INTERFACE
!     ---------

!        CALL GETSNOW(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
!                     KFLPOS,KSBPOS,
!                     KN,PVALUES,KDIM1,KDIM2,
!                     LDQC,LDBIAS,KOFFSET,
!                     PSNOW,KSNFLG,LDBIASCVT)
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
!            PSNOW   = SNOW
!            KSNFLG  = SNOW FLAG
!            LDBIASCVT= BIAS CORRECTED VALUE TAKEN

!        GETSNOW IS CALLED BY SUBROUTINE LANSUIN

!     METHOD
!     ------

!        THE OBSERVED SNOW AND ITS FLAG ARE FOUND FROM BUFR REPORT.

!     EXTERNALS
!     ---------

!        ENDRUN   - ABORT
!        GETVLFL  - GET VALUE/FLAG

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE COMBUFR  , ONLY : NBSNOPOS
      USE YOMBOCTP , ONLY : NBOTLSUR
      USE YOMNUMC  , ONLY : NMDI     ,RADIANS  ,RTT      ,R2ES     ,
     &            R3LES    ,R3IES    ,R4LES    ,R4IES    ,RTWAT    ,
     &            RTICE    ,RMDI     ,EPSMAC
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
      REAL
     & PVALUES(KDIM1,KDIM2) 

!-----------------------------------------------------------------------

      INTEGER
     & KFLPOS (KDIM1,KDIM2)      ,     KSBPOS (KDIM1,KDIM2)

!-----------------------------------------------------------------------

#include "stmfun.h"
!*

!        0.             PRESET
!                       ------

      ISNOW  =  NBSNOPOS(KBCDSQNO         )
      IF(ISNOW.NE.NMDI)       THEN
        ISNOW   = ISNOW + KOFFSET
      ELSE
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETSNOW'')')
        WRITE(NOUT,'('' SNOW POS. NOT DEFINED'')')
        WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)') KBOBTYP
        WRITE(NOUT,'('' BUFR SUBTYPE  :'',I10)') KBCDTYP
        CALL ENDRUN  
      ENDIF

      ZSNOW  = RMDI
      ISNFLG =    0
!*
!-----------------------------------------------------------------------

!        1.             LAND SURFACE
!                       ------------

      IF(KBOBTYP.EQ.NBOTLSUR)                THEN

!*          1.1         SNOW

        CALL GETVLFL(KFLPOS,KSBPOS,
     &   KN,PVALUES,KDIM1,KDIM2,
     &   LDQC,LDBIAS,
     &   ISNOW ,
     &   ZSNOW ,ISNFLG,LDBIASCVT)
        PSNOW  = ZSNOW
        KSNFLG = ISNFLG
!*
!-----------------------------------------------------------------------

!        2.             OTHER OBS. TYPES
!                       ----------------

      ELSE
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETSNOW'')')
        WRITE(NOUT,'('' SNOW INFORMATION IS ASSUMED TO BE ONLY'',
     &   '' PRESENT IN LAND SURFACE OBSERVATIONS'')')
        WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)') KBOBTYP
        WRITE(NOUT,'('' BUFR SUBTYPE  :'',I10)') KBCDTYP
        CALL ENDRUN  
      ENDIF
!*
!-----------------------------------------------------------------------

!        3.             RETURN
!                       ------

      RETURN
      END SUBROUTINE GETSNOW
