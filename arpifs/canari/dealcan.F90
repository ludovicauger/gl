SUBROUTINE DEALCAN
!****-------------------------------------------------------------------
!**** *DEALCAN* - Deallocate space for analysis grid and diagnostic fields.
!****  Called by FREEMEM
!        R. El Khatib : 01-08-07 Pruning options
!****-------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMOBA   , ONLY : MUTILW
USE QALORI   , ONLY : QCAGUE   ,QCAOBS
USE QAGPSF   , ONLY : RSGHUM   ,RSGPHI
USE QAPDGU   , ONLY : NBPOINT  ,RMOY1    ,RMOY2    ,RMIN     ,&
                     &RMAX     ,RPLACE

IMPLICIT NONE

!-----------------------------------------------------------------------

IF (ALLOCATED(MUTILW )) DEALLOCATE(MUTILW )

IF (ALLOCATED(QCAGUE )) DEALLOCATE(QCAGUE )
IF (ALLOCATED(QCAOBS )) DEALLOCATE(QCAOBS )

IF (ALLOCATED(RSGPHI )) DEALLOCATE(RSGPHI )
IF (ALLOCATED(RSGHUM )) DEALLOCATE(RSGHUM )

IF (ALLOCATED(NBPOINT)) DEALLOCATE(NBPOINT)
IF (ALLOCATED(RMOY1  )) DEALLOCATE(RMOY1  )
IF (ALLOCATED(RMOY2  )) DEALLOCATE(RMOY2  )
IF (ALLOCATED(RMIN   )) DEALLOCATE(RMIN   )
IF (ALLOCATED(RMAX   )) DEALLOCATE(RMAX   )
IF (ALLOCATED(RPLACE )) DEALLOCATE(RPLACE )

!-----------------------------------------------------------------------
RETURN
END SUBROUTINE DEALCAN
