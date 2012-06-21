SUBROUTINE THIPERR(PLEV1,PLEV2,KOBTYP,KCDTYP,PLAT,PLON,POBTIM,PWEIGHT,PERERR)

!**** SUBROUTINE OBSPERR - THICKNESS PERSISTENCE ERROR (TERM 2
!                          AND FINAL)

!        D. VASILJEVIC    ECMWF    17/10/1994

!     PURPOSE
!     -------

!        FINAL THICKNESS PERSISTENCE ERROR

!**   INTERFACE
!     ---------

!        CALL THIPERR(PLEV1,PLEV2,
!                     KOBTYP,KCDTYP,PLAT,PLON,POBTIM,
!                     PWEIGHT,PERERR)

!     WHERE:
!            PLEV1  = PRESSURE LEVEL 1 (VERTICAL REF. 1)
!            PLEV2  = PRESSURE LEVEL 2 (VERTICAL REF. 2)
!            KOBTYP = OBS. TYPE
!            KCDTYP = CODE TYPE  
!            PLAT   = LAT.
!            PLON   = LON.
!            POBTIM = TIME DIFFERENCE
!            PWEIGHT= WEIGHT
!            PERERR = FINAL PER. ERR.

!        THIPERR IS CALLED BY SUBROUTINE THICPWC

!     METHOD
!     ------


!**   HISTORY
!     -------


!-----------------------------------------------------------------------



#include "tsmbkind.h"

USE YOMNUMC  , ONLY : RMDI

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KCDTYP
INTEGER_M :: KOBTYP

!     DUMMY REAL SCALARS
REAL_B :: PERERR
REAL_B :: PLAT
REAL_B :: PLEV1
REAL_B :: PLEV2
REAL_B :: PLON
REAL_B :: POBTIM
REAL_B :: PWEIGHT


!     LOCAL REAL SCALARS
REAL_B :: ZPERER2



!*

!        1.       THICKNESS PERSISTENCE ERROR (TERM 2)
!                 ------------------------------------

ZPERER2 = RMDI


!-----------------------------------------------------------------------

!*       2.       DEFINE WEIGHT (IT IS AN INPUT ARGUMENT NOW)
!                 ------------------------------------------


!*
!-----------------------------------------------------------------------

!        3.       FIND OUT LAYER
!                 --------------

!*
!-----------------------------------------------------------------------

!        4.       FINAL PERSISTENCE ERROR
!                 -----------------------

PERERR  =  RMDI
!*
!-----------------------------------------------------------------------

!        5.       RETURN
!                 ------

RETURN
END SUBROUTINE THIPERR
