SUBROUTINE SETBSATS(KOUT)

!**** SUBROUTINE SETBSATS - DEFINE EXPECTED EXPANDED BUFR FORMAT FOR
!                           SATELLITE SOUNDING OBSERVATION TYPE AS WELL
!                           AS A NUMBER OF LOOKUP TABLES

!        D. VASILJEVIC     ECMWF     01/07/94

!     PURPOSE
!     -------

!        DEFINE THE EXPECTED EXPANDED BUFR FORMAT FOR SATELLITE
!     SOUNDING OBSERVATION TYPES AS WELL AS A NUMBER OF LOOKUP TABLES

!**   INTERFACE
!     ---------

!        CALL SETBSATS(KOUT)
!     WHERE:
!           KOUT = OUTPUT UNIT

!        SETBSATS IS CALLED BY

!     METHOD
!     ------

!        EXPECTED EXPANDED BUFR FORMAT IS STORE IN ARRAYS CBNAMES,
!     CBUNITS AND NBDESCR.

!     EXTERNALS
!     ---------

!        SETBSSHI  - DEFINE HIGH RES.
!        SETBSSLT  - DEFINE LOW LEVEL TEMP.
!        SETBSSPA  - DEFINE OLD PAOB
!        SETBSSHT  - DEFINE HIGH LEVEL TEMP.
!        SETBSSPW  - DEFINE PWC
!        SETBSSME  - DEFINE MERGED
!        SETBSSRO3 - DEFINE RETRIEVED OZONE LAYERS

!     MODIFICATIONS
!     -------------
!     2000-01-05 E. HOLM: CALL TO SETBSSRO3


!-----------------------------------------------------------------------



!*

!        7.             DEFINE EXPANDED BUFR FORMAT FOR SAT. SOUND.
!                       -------------------------------------------


!*          7.1         HIGH RESOLUTION TOVS (SUBTYPES:0,51,53,54)


USE PARKIND1  ,ONLY : JPIM

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KOUT

#include "setbsspa.intfb.h"
#include "setbsslt.intfb.h"
#include "setbsshi.intfb.h"
#include "setbsspw.intfb.h"
#include "setbssht.intfb.h"
#include "setbssme.intfb.h"
#include "setbssro3.intfb.h"

CALL SETBSSHI(KOUT)

!*          7.3         TOVS/SATEM, LOW LEVEL TEMPERATURES

CALL SETBSSLT(KOUT)

!*          7.5         OLD PAOB

CALL SETBSSPA(KOUT)

!*          7.6         TOVS/SATEM , HIGH LEVEL TEMPERATURES


CALL SETBSSHT(KOUT)

!*          7.8         SATEM/TOVS, PWC

CALL SETBSSPW(KOUT)

!*          7.10        MERGED SATEM/TOVS

CALL SETBSSME(KOUT)

!*          7.11        RETRIEVED OZONE LAYERS

CALL SETBSSRO3(KOUT)
!*
!-----------------------------------------------------------------------

!        11.            RETURN
!                       ------

RETURN
END SUBROUTINE SETBSATS
