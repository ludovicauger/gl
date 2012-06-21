      SUBROUTINE THIPERR(PLEV1,PLEV2,
     &                   KOBTYP,KCDTYP,PLAT,PLON,POBTIM,
     &                   PWEIGHT,PERERR)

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



      USE YOMNUMC  , ONLY : RMDI

#include "implic.h"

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
