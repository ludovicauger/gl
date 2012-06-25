SUBROUTINE DEALLMSE

!**** *DEALLMSE*  - Deallocate Surfex elementary surfaces

!     Purpose.
!     --------
!        Interface to deallocate Surfex elementary surfaces

!**   Interface.
!     ----------
!        *CALL* *DEALLMSE*

!        Explicit arguments :
!        --------------------
!           None.

!        Implicit arguments :
!        --------------------
!           None.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Author.
!     -------
!         RYAD EL KHATIB *METEO-FRANCE*

!     Modifications.
!     --------------
!        ORIGINAL : 30-Apr-2010
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE MODI_DEALLOC_SURFEX

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('DEALLMSE',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

CALL DEALLOC_SURFEX

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('DEALLMSE',1,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

END SUBROUTINE DEALLMSE
