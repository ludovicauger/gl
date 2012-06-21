SUBROUTINE DEALCLIA

!     PURPOSE.
!     --------

!       This routine deallocates arrays in PTRSPOR
!       (used in the computation of spectral orography)

!**   INTERFACE.
!     ----------

!     CALL DEALCLIA

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------

!     AUTHORS.
!     --------

!        D. GIARD  16 NOV 01 from ALCLIA

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : LELAM
USE PTRSPOR  , ONLY : XRNM     ,XSNM     ,XREV     ,XPDS     ,&
 & XENM     ,XPDE     ,XDIA     ,XDIAN    ,XDIAM    ,XEXT  

IMPLICIT NONE

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('DEALCLIA',0,ZHOOK_HANDLE)
DEALLOCATE ( XRNM )
DEALLOCATE ( XSNM )
DEALLOCATE ( XREV )
DEALLOCATE ( XPDS )
DEALLOCATE ( XENM )
DEALLOCATE ( XPDE )
DEALLOCATE ( XDIA )
DEALLOCATE ( XEXT )
IF (LELAM) THEN
  DEALLOCATE ( XDIAN )
  DEALLOCATE ( XDIAM )
ENDIF

IF (LHOOK) CALL DR_HOOK('DEALCLIA',1,ZHOOK_HANDLE)
END SUBROUTINE DEALCLIA
