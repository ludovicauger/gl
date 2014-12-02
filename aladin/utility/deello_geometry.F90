SUBROUTINE DEELLO_GEOMETRY

!**** *DEELLO_GEOMETRY * - Routine to deallocate space for model geometry

!     Purpose.
!     --------
!           Deallocate space for the modeel geometry.

!**   Interface.
!     ----------
!        *CALL* *DEELLO_GEOMETRY*

!     Explicit arguments :  None
!     --------------------

!     Implicit arguments :
!     --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        T. Wilhelmsson ECMWF
!        Original : 2013-09-26

!     Modifications.
!     --------------
!      T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YEMLAP   , ONLY : YRLEP

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('DEELLO_GEOMETRY',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*        1.    DEALLOCATE
!               ----------

IF (ASSOCIATED(YRLEP))    DEALLOCATE(YRLEP)


IF (LHOOK) CALL DR_HOOK('DEELLO_GEOMETRY',1,ZHOOK_HANDLE)

END SUBROUTINE DEELLO_GEOMETRY
