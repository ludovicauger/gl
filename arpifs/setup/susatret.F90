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

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMSTRE  , ONLY : RCLEAR   ,RPCLOU   ,RCLOUD   ,NCLEAR   ,&
 & NPCLOU   ,NCLOUD  

!*       1.         INPUT (BUFR) RETRIEVAL CODES
!                   ----------------------------

!*          1.1     CLEAR

IMPLICIT NONE
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('SUSATRET',0,ZHOOK_HANDLE)
RCLEAR       = 32._JPRB

!*          1.2     PARTLY CLOUDY

RPCLOU       = 16._JPRB

!*          1.3     CLOUDY

RCLOUD       =  8._JPRB
!*
!-----------------------------------------------------------------------

!        2.         OUTPUT (CMA/ODB) RETRIEVAL CODES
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

IF (LHOOK) CALL DR_HOOK('SUSATRET',1,ZHOOK_HANDLE)
END SUBROUTINE SUSATRET
