SUBROUTINE GETCPARAM(KNAV)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK    ,DR_HOOK
USE CPARAM    ,ONLY : JPNAV

!    *GETCPARAM*  - GET VARIABLES FROM MODULE CPARAM

!     PURPOSE.
!     --------
!        TO GET VARIABLES FROM MODULE CPARAM.
!        THIS SUBROUTINE IS SUPPOSED TO BE USED AS AN INTERFACE.

!**   INTERFACE.
!     ----------
!       *CALL* *GETCPARAM(...)

!     EXPLICIT ARGUMENTS
!     ------------------
!       KNAV :

!     IMPLICIT ARGUMENTS
!     ------------------
!       Module CPARAM

!     METHOD
!     ------

!     EXTERNALS
!     ---------

!     REFERENCE
!     ---------

!     AUTHOR
!     ------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS
!     -------------
!        ORIGINAL : 04-10-12

! ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) ,OPTIONAL,INTENT(OUT) :: KNAV

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GETCPARAM',0,ZHOOK_HANDLE)

!         1. Get variables
!            -------------

IF (PRESENT(KNAV)) KNAV=JPNAV


IF (LHOOK) CALL DR_HOOK('GETCPARAM',1,ZHOOK_HANDLE)

END SUBROUTINE GETCPARAM
