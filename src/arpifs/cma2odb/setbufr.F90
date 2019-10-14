SUBROUTINE SETBUFR(KOUT)

!**** SUBROUTINE SETBUFR - SETUP BUFR

!        D.VASILJEVIC     ECMWF     1/7/94

!     PURPOSE
!     -------

!        BUFR SETUP

!**   INTERFACE
!     ---------

!        CALL SETBUFR(KOUT)
!     WHERE:
!           KOUT = OUTPUT UNIT

!        SETBUFR IS CALLED BY

!     METHOD
!     ------

!        BUFR RELEVANT PARAMETERS/FORMATS/ARRAYS ARE DEFINED.

!     EXTERNALS
!     ---------

!        SETBUFRF - BUFR FORMAT
!        SETBUFRD - BUFR DESCRIPTIONS

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM

USE COMBUFR  , ONLY : NBUCDL   ,NBUEDL   ,NBUDLEN  ,NBUDYEA  ,&
            &NBUDMON  ,NBUDDAY  ,NBUDHOU  ,NBUDMIN

!*

!        1.             BUFR DEFINITION
!                       ---------------


!*          1.0         BUFR DDR FORMAT


!*          1.0.1       BUFR DDR (COMPRESSED) LENGTH


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KOUT

#include "setbufrd.intfb.h"
#include "setbufrf.intfb.h"

NBUCDL =  2

!*          1.0.2       BUFR DDR (EXPANDED) LENGTH

NBUEDL = 16

!*          1.0.3       BUFR DDR LEN. POSITION

NBUDLEN=  1

!*          1.0.4       BUFR DDR YEAR POSITION

NBUDYEA=  9

!*          1.0.5       BUFR DDR MONTH POSITION

NBUDMON=  8

!*          1.0.6       BUFR DDR DAY POSITION

NBUDDAY=  7

!*          1.0.7       BUFR DDR HOUR POSITION

NBUDHOU= 10

!*          1.0.8       BUFR DDR MINUTE POSITION

NBUDMIN= 11

!*          1.1         BUFR FORMAT

CALL SETBUFRF(KOUT)

!*          1.2         BUFR DESCRIPTIONS

CALL SETBUFRD(KOUT)

!*          1.3         BUFR DEFINITION DONE

!WRITE(KOUT,'(''0BUFR SETUP'')')
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE SETBUFR
