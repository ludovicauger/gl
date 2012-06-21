      SUBROUTINE PWCOERR(KOBTYP,KSQOBTYP,KCDTYP,KSQCDTYP,PLAT,PLON,
     &                   PRES1,PRES2,CDERROR,
     &                   POBSERR                                   )

!****  SUBROUTINE PWCOERR - PWC OBSERVATION ERROR

!         D. VASILJEVIC     ECMWF    21/10/94

!      PURPOSE
!      -------

!        RETRIEVE PWC OBSERVATION ERROR

!**   INTERFACE
!     ---------

!        CALL PWCOERR(KOBTYP,KSQOBTYP,KCDTYP,KSQCDTYP,PLAT,PLON,
!                     PRES1,PRES2,CDERROR,
!                     POBSERR                                   )
!     WHERE:
!           KOBTYP   = OBS. TYPE
!           KSQOBTYP = OBS. TYPE SQ. NO.
!           KCDTYP   = CODE TYPE
!           KSQCDTYP = CODE TYPE SQ. NO.
!           PLAT     = LATITUDE
!           PLON     = LONGITUDE
!           PRES1    = PRESSURE (VERTICAL REF. 1)
!           PRES2    = PRESSURE (VERTICAL REF. 2)
!           CDERROR  = ERROR TYPE
!           POBSERR  = OBS. ERROR

!         PWCOERR IS CALLED BY SUBROUTINE THICPWC

!     METHOD
!     ------

!        THE OBSERVATION ERROR IS ASSIGNED DEPENDING ON THE OBSERVATION
!     TYPE, ITS VERTICAL POSITION.

!     EXTERNALS
!     ---------

!        ENDRUN - ABORT

!**   MODIFICATIONS
!     -------------

!-----------------------------------------------------------------------


      USE YOMNUMC  , ONLY : RMDI
      USE YOMOERR  , ONLY : RROUND

#include "implic.h"
      CHARACTER*(*)
     & CDERROR
!*
!-----------------------------------------------------------------------

!        0.       PRESET
!                 ------


!*          0.1   MISSING IND. FOR OBS. ERROR

      POBSERR= RMDI

!*          0.2   GEOGRAPHICAL AREA TO AREA 1

      IAREA  =   1
!*
!-----------------------------------------------------------------------


!        1.       PWC ERRORS
!                 ----------


!*          1.1   FIND OUT LAYER


!*          1.2   ASSIGN ERROR

      POBSERR = RROUND
!*
!-----------------------------------------------------------------------

!        2.       RETURN
!                 ------

      RETURN
      END SUBROUTINE PWCOERR
