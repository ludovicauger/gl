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

#include "tsmbkind.h"

USE YOMCT0   , ONLY : LELAM
USE PTRSPOR  , ONLY : XRNM     ,XSNM     ,XREV     ,XPDS     ,&
           &XENM     ,XPDE     ,XDIA     ,XDIAN    ,XDIAM    ,XEXT

IMPLICIT NONE

!     ------------------------------------------------------------------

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

RETURN
END SUBROUTINE DEALCLIA
