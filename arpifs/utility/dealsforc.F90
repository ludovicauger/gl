SUBROUTINE DEALSFORC

!**** *DEALSFORC* - Deallocate the working arrays for large scale forcing

!     Purpose.
!     -------
!           Deallocation of the working arrays used for large scale forcing

!**   Interface.
!     ---------
!     *CALL* * DEALSFORC*

!     Explicit arguments :  None
!     --------------------
!        Called by FREEMEM

!     Method.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!        DEALLOCATE 

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL : 15-Jun-2012

!     MODIFICATIONS.
!     --------------
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLSFORC ,ONLY : NGEOST_UV_TIME, NUV_ADV_TIME, NT_ADV_TIME, NQV_ADV_TIME, &
 & NLSW_TIME, NLSOMEGA_TIME, NT_SH_ADV_TIME, NT_LH_ADV_TIME  
!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('DEALSFORC',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*        1.    DEALLOCATE
!               ----------

IF (ALLOCATED(NGEOST_UV_TIME)) DEALLOCATE(NGEOST_UV_TIME)
IF (ALLOCATED(NUV_ADV_TIME)) DEALLOCATE(NUV_ADV_TIME)
IF (ALLOCATED(NT_ADV_TIME)) DEALLOCATE(NT_ADV_TIME)
IF (ALLOCATED(NQV_ADV_TIME)) DEALLOCATE(NQV_ADV_TIME)
IF (ALLOCATED(NLSW_TIME)) DEALLOCATE(NLSW_TIME)
IF (ALLOCATED(NLSOMEGA_TIME)) DEALLOCATE(NLSOMEGA_TIME)
IF (ALLOCATED(NT_SH_ADV_TIME)) DEALLOCATE(NT_SH_ADV_TIME)
IF (ALLOCATED(NT_LH_ADV_TIME)) DEALLOCATE(NT_LH_ADV_TIME)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('DEALSFORC',1,ZHOOK_HANDLE)
END SUBROUTINE DEALSFORC


