      SUBROUTINE TOVSLRIS(KBCDTYP,KINS,KDPT,KSTID,
     &                    KA,KB,KC,KV,KW,KX,KY,KZ )

!**** SUBROUTINE TOVSLRIS - LOW RESOLUTION TOVS INSTRUMENT SPECIFICATION

!        D. VASILJEVIC   ECMWF     24/02/95

!     PURPOSE
!     -------

!        CONSTRUCT INSTRUMENT SPECIFICATION/TYPE FOR LOW RESOLUTION
!     TOVS

!**   INTERFACE
!     ---------

!        CALL TOVSLRIS(KBCDTYP,KINS,KDPT,KSTID,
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

!        TOVSLRIS IS CALLED BY SUBROUTINE OBINSSP

!     METHOD
!     ------

!        SEE RESEARCH MANUAL 5, TABLE 7.13 FOR A DESCRIPTION OF THE TOVS
!     INSTRUMENT SPECIFICATION WORD.

!     EXTERNALS
!     ---------

!        NONE

!     MODIFICATIONS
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

      IV    = 0
      IW    = 0
      IX    = 0
      IY    = 0
      IZ    = 0

      IHIRS = 0
      IMSU  = 0
      ISSU  = 0

!*          1.1         MISSING VALUE FOR INSTRUMENT WORD

      IF(KINS .EQ.NBITS( 9).OR.
     &   KINS .EQ.     NMDI    )                    GO TO 2

      IHIRS = IBITS(KINS, 8,1)
      IMSU  = IBITS(KINS, 7,1)
      ISSU  = IBITS(KINS, 6,1)

!*          1.2         V - CHANNEL COMBINATIONS USED TO OBTAIN LAYER
!                       PWC FOR SURFACE-700MB, 700-500MB AND 500-300MB

      IF(KBCDTYP.EQ.72)                  THEN
        IF(IHIRS.EQ.1.AND.
     &   IMSU .EQ.1     )             THEN
          IV = 1
        ELSEIF(IHIRS.EQ.1)             THEN
          IV = 2
        ENDIF
      ENDIF

!*          1.3         Y - CHANNEL COMBINATIONS USED TO OBTAIN
!                       TROPOSPHERIC LAYER TEMPERATURES

      IF(KBCDTYP.EQ.71)                 THEN
        IF(IHIRS.EQ.1.AND.
     &   IMSU .EQ.1     )               THEN
          IY = 1
        ELSEIF(IHIRS.EQ.1)               THEN
          IY = 3
        ELSEIF(IMSU .EQ.1)               THEN
          IY = 4
        ENDIF
      ENDIF

!*          1.4         Z - CHANNEL COMBINATIONS USED TO OBTAIN
!                       STRATOSPHERIC LAYER TEMPERATURES

      IF(KBCDTYP.EQ.73)                 THEN
        IF(IHIRS.EQ.1.AND.
     &   ISSU .EQ.1.AND.
     &   IMSU .EQ.1     )               THEN
          IZ = 1
        ELSEIF(IHIRS.EQ.1.AND.
     &   IMSU .EQ.1     )          THEN
          IZ = 2
        ELSEIF(ISSU .EQ.1.AND.
     &   IMSU .EQ.1     )          THEN
          IZ = 3
        ELSEIF(IHIRS.EQ.1.AND.
     &   ISSU .EQ.1     )          THEN
          IZ = 4
        ELSEIF(IHIRS.EQ.1     )          THEN
          IZ = 5
        ELSEIF(IMSU .EQ.1     )          THEN
          IZ = 6
        ENDIF
      ENDIF
!*
!-----------------------------------------------------------------------

!        2.             DATA PROCESSING TECHNIQUE
!                       -------------------------

 2    CONTINUE

!*          2.1         MISSING VALUES FOR DATA PROCESSING TECHNIQUE
!                       AND INSTRUMENT SPECIFICATION WORD

      IF(KDPT.EQ.NBITS( 8).OR.
     &   KDPT.EQ.     NMDI    )                  THEN
        IF(KINS.EQ.NBITS( 9).OR.
     &   KINS.EQ.     NMDI    )                  THEN
          IA = 0
          IB = 0
          IC = 0

!*          2.2         DATA PROCESSING TECHNIQUE MISSING. USE
!                       INSTRUMENT SPECIFICATION WORD TO TRY TO DEDUCE
!                       DATA PROCESSING TECHNIQUE (CAN'T DISTINGUISH
!                       BETWEEN CLEAR AND PARTLY CLOUDY)

        ELSE
          IF(IHIRS.EQ.1)                          THEN
            IA = 1
            IB = 1
            IC = 1
          ELSE
            IA = 0
            IB = 0
            IC = 0
          ENDIF
        ENDIF
        GO TO 3
      ENDIF

!*          2.3         DATA PROCESSING TECHNIQUE SPECIFIED
!                       A - CLEAR RADIANCES
!                       B - CLOUDY RADIANCES

      ICLR  = IBITS(KDPT, 5,1)
      IPCLD = IBITS(KDPT, 4,1)
      ICLD  = IBITS(KDPT, 3,1)
      IF(ICLR.EQ.1)                             THEN
        IA = 1
        IB = 1
      ELSEIF(IPCLD.EQ.1)                       THEN
        IA = 2
        IB = 1
      ELSE
        IA = 0
        IB = 2
      ENDIF

!*          2.4         C - STATISTICAL RETRIEVAL METHOD

      IS = IBITS(KDPT, 6,1)
      IF(IS.EQ.1)                               THEN
        IC = 1
      ELSE
        IC = 0
      ENDIF
!*
!-----------------------------------------------------------------------

!        3.             INSTRUMENT SPECIFICATION/TYPE
!                       -----------------------------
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
      END SUBROUTINE TOVSLRIS
