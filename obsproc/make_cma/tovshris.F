      SUBROUTINE TOVSHRIS(KBCDTYP,KCHAN,KINS,KDPT,KSTID,
     &                    KA,KB,KC,KV,KW,KX,KY,KZ       )

!**** SUBROUTINE TOVSHRIS - CONSTRUCT HIGH RES. TOVS INSTRUMENT
!                           SPECIFICATION

!        D. VASILJEVIC     ECMWF     24/02/95

!     PURPOSE
!     -------

!        CONSTRUCT INSTRUMENT SPECIFICATION/TYPE FOR HIGH RES. TOVS

!**   INTERFACE
!     ---------

!        CALL TOVSHRIS(KBCDTYP,KCHAN,KINS,KDPT,KSTID,
!                      KA,KB,KC,KV,KW,KX,KY,KZ )

!     WHERE:
!           KBCDTYP = BUFR CODE TYPE
!           KINS    = INPUT SATELLITE INSTRUMENT VALUE (BUFR TABLE 2021)
!           KDPT    = INPUT DATA PROCESSING TECHNIQUE (BUFR TABLE 2022)
!           KSTID   = SATELLITE ID.
!           KA      = OUTPUT A PARAM.
!           KB      = OUTPUT B PARAM.
!           KC      = OUTPUT C PARAM.
!           KV      = OUTPUT V PARAM.
!           KW      = OUTPUT W PARAM.
!           KX      = OUTPUT X PARAM.
!           KY      = OUTPUT Y PARAM.
!           KZ      = OUTPUT Z PARAM.

!        TOVSHRIS IS CALLED BY SUBROUTINE OBINSSP

!     METHOD
!     ------

!        SEE RESEARCH MANUAL 5, TABLE 7.13 FOR A DESCRIPTION OF THE TOVS
!     INSTRUMENT SPECIFICATION WORD.

!**   EXTERNALS
!     ---------

!        NONE

!**   MODIFICATIONS
!     -------------

!-----------------------------------------------------------------------


      USE YOMNUMC  , ONLY : NMDI     ,NBITS    ,RADIANS  ,RTT      ,
     &            R2ES     ,R3LES    ,R3IES    ,R4LES    ,R4IES    ,
     &            RTWAT    ,RTICE    ,EPSMAC

#include "implic.h"

!-----------------------------------------------------------------------

#include "stmfun.h"
!*

!        1.             CHANNEL COMBINATIONS
!                       --------------------


!*          1.1         MISSING VALUE FOR CHANNEL WORD

      IF(KCHAN.EQ.NBITS (25).OR.
     &   KCHAN.EQ.      NMDI    ) THEN
        IV=0
        IW=0
        IX=0
        IY=0
        IZ=0
        GO TO 2
      ENDIF

!*          1.2         V - CHANNEL COMBINATIONS USED TO OBTAIN LAYER
!                       PWC FOR SURFACE-700MB, 700-500MB AND 500-300MB

      IG1H = IBITS(KCHAN,23,1)
      IG1M = IBITS(KCHAN,22,1)
      IF(IG1H.EQ.0.AND.
     &   IG1M.EQ.0     )          THEN
        IV = 0
      ELSEIF(IG1M.EQ.1)          THEN
        IV = 1
      ELSE
        IV = 2
      ENDIF

!*          1.3         W - CHANNEL COMBINATIONS USED TO OBTAIN
!                       TROPOPAUSE TEMPERATURE AND PRESSURE

      IG2H = IBITS(KCHAN,19,1)
      IG2M = IBITS(KCHAN,18,1)
      IF(IG2H.EQ.0.AND.
     &   IG2M.EQ.0     )          THEN
        IW = 0
      ELSEIF(IG2H.EQ.1)          THEN
        IW = 1
      ELSE
        IW = 2
      ENDIF

!*          1.4         X - CHANNEL COMBINATIONS USED TO OBTAIN OZONE

      IG3H1 = IBITS(KCHAN,15,1)
      IG3H2 = IBITS(KCHAN,14,1)
      IG3M  = IBITS(KCHAN,13,1)
      IF(IG3H1.EQ.0.AND.
     &   IG3H2.EQ.0.AND.
     &   IG3M .EQ.0     )         THEN
        IX = 0
      ELSEIF(IG3H1.EQ.1)         THEN
        IF(IG3M.EQ.1)               THEN
          IX = 1
        ELSE
          IX = 2
        ENDIF
      ELSEIF(IG3H2.EQ.1)         THEN
        IF(IG3M.EQ.1)               THEN
          IX = 3
        ELSE
          IX = 4
        ENDIF
      ELSE
        IX = 1
      ENDIF

!*          1.5         Y - CHANNEL COMBINATIONS USED TO OBTAIN
!                       TROPOSPHERIC LAYER TEMPERATURES

      IG4H1 = IBITS(KCHAN,10,1)
      IG4H2 = IBITS(KCHAN, 9,1)
      IG4M  = IBITS(KCHAN, 8,1)
      IG4S  = IBITS(KCHAN, 7,1)
      IF(IG4H1.EQ.0.AND.
     &   IG4H2.EQ.0.AND.
     &   IG4M .EQ.0.AND.
     &   IG4S .EQ.0     )         THEN
        IY = 0
      ELSEIF(IG4H1.EQ.1)         THEN
        IF(IG4M.EQ.1)               THEN
          IY = 1
        ELSE
          IY = 3
        ENDIF
      ELSEIF(IG4H2.EQ.1)         THEN
        IY = 2
      ELSEIF (IG4M.EQ.1)         THEN
        IY = 4
      ELSE
        IY = 5
      ENDIF

!*          1.6         Z - CHANNEL COMBINATIONS USED TO OBTAIN
!                       STRATOSPHERIC LAYER TEMPERATURES

      IG5H = IBITS(KCHAN, 4,1)
      IG5S = IBITS(KCHAN, 3,1)
      IG5M = IBITS(KCHAN, 2,1)
      IF(IG5H.EQ.0.AND.
     &   IG5M.EQ.0.AND.
     &   IG5S.EQ.0     )          THEN
        IZ = 0
      ELSEIF(IG5H.EQ.1)          THEN
        IF(IG5M.EQ.1.AND.
     &   IG5S.EQ.1     )          THEN
          IZ = 1
        ELSEIF(IG5S.EQ.1)          THEN
          IZ = 4
        ELSEIF(IG5M.EQ.1)          THEN
          IZ = 2
        ELSE
          IZ = 5
        ENDIF
      ELSEIF(IG5S.EQ.1)          THEN
        IZ = 3
      ELSE
        IZ = 6
      ENDIF
!*
!-----------------------------------------------------------------------

!        2.             DATA PROCESSING TECHNIQUE
!                       -------------------------

 2    CONTINUE

!*          2.1         MISSING VALUE FOR DATA PROCESSING TECHNIQUE

      IF(KDPT.EQ.NBITS( 7).OR.
     &   KDPT.EQ.     NMDI    )      THEN
        IA = 0
        IB = 0
        IC = 0
        GO TO 3
      ENDIF

!*          2.2         A - CLEAR RADIANCES
!                       B - CLOUDY RADIANCES

      ICLR  = IBITS(KDPT, 5,1)
      IPCLD = IBITS(KDPT, 4,1)
      ICLD  = IBITS(KDPT, 3,1)
      IF(ICLR.EQ.1)                  THEN
        IA = 1
        IB = 1
      ELSEIF(IPCLD.EQ.1)            THEN
        IA = 2
        IB = 1
      ELSE
        IA = 0
        IB = 2
      ENDIF

!*          2.3         C - STATISTICAL RETRIEVAL METHOD

      IS = IBITS(KDPT, 6,1)
      IF(IS.EQ.1)                    THEN
        IC = 1
      ELSE
        IC = 0
      ENDIF
!*
!-----------------------------------------------------------------------

!        3.             INSTRUMENT SPECIFICATION
!                       ------------------------

 3    CONTINUE

!*          3.1         INSTRUMENT SPECIFICATION PARAMETERS

      KA = IA
      KB = IB
      KC = IC
      KV = IV
      KW = IW
      KX = IX
      KY = IY
      KZ = IZ
!*
!-----------------------------------------------------------------------

!        4.             RETURN
!                       ------

      RETURN
      END SUBROUTINE TOVSHRIS
