      SUBROUTINE SUSATRET

!**** SUBROUTINE SUSATRET -  SET SATELLITE RETRIEVAL CODES

!        D. VASILJEVIC    ECMWF    07/09/1994

!**   PURPOSE
!     -------

!        SATELLITE RETRIEVAL CODES

!**   INTERFACE
!     ---------

!        SUSATRET IS CALLED BY

!**   METHOD
!     ------

!        SATELLITE RETRIEVAL CODES ARE DEFINED.

!**   EXTERNALS
!     ---------


!**   MODIFICATIONS
!     -------------

!-----------------------------------------------------------------------


      USE YOMSTRE  , ONLY : RCLEAR   ,RPCLOU   ,RCLOUD   ,NCLEAR   ,
     &            NPCLOU   ,NCLOUD

#include "implic.h"

!*       1.         INPUT (BUFR) RETRIEVAL CODES
!                   ----------------------------


!*          1.1     CLEAR

      RCLEAR       = 32.

!*          1.2     PARTLY CLOUDY

      RPCLOU       = 16.

!*          1.3     CLOUDY

      RCLOUD       =  8.
!*
!-----------------------------------------------------------------------


!        2.         OUTPUT (CMA) RETRIEVAL CODES
!                   ----------------------------


!*          2.1     CLEAR

      NCLEAR       =  1

!*          2.2     PARTLY CLOUDY

      NPCLOU       =  2

!*          2.3     CLOUDY

      NCLOUD       =  3
!*
!-----------------------------------------------------------------------


!        3.         RETURN
!                   ------

      RETURN
      END SUBROUTINE SUSATRET
