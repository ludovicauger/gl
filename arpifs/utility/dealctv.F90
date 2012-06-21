SUBROUTINE DEALCTV

!**** *DEALCTV* - ROUTINE TO DEALLOCATE SPACE FOR CONTROL VARIABLE

!     Purpose.
!     --------
!        Deallocate space for arrays depending on the size of the
!        control variable.

!**   Interface.
!     ----------
!        *CALL* *DEALCTV

!        Explicit arguments : None
!        --------------------

!        Implicit arguments :
!        --------------------
!        COMMON YOMCVA
!        COMMON POMCVA

!     Method.
!     -------
!        See documentation

!     Externals.    DEALLOCATE
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        R. El Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original   95-09-28
!     E.Andersson   96-08-01 : Precalculated SQRT(SCALP)
!     R. El Khatib  01-08-07 Pruning options
!     Y.Tremolet    02-08-06  Use control_vectors.
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCVA   , ONLY : NVA3D    ,NVA2D    ,VAZX     ,VAZG     ,&
            & SCALP_DV, RSCALP_DV, SCALPSQRT_DV, RSCALPSQRT_DV
USE CONTROL_VECTORS

IMPLICIT NONE

!------------------------------------------------------

!*        1.    DEALLOCATE
!               ----------

IF (ALLOCATED(NVA3D)) DEALLOCATE(NVA3D)
IF (ALLOCATED(NVA2D)) DEALLOCATE(NVA2D)
CALL DEALLOCATE_CTLVEC(VAZX)
CALL DEALLOCATE_CTLVEC(VAZG)
CALL DEALLOCATE_CTLVEC(SCALP_DV)
CALL DEALLOCATE_CTLVEC(RSCALP_DV)
CALL DEALLOCATE_CTLVEC(SCALPSQRT_DV)
CALL DEALLOCATE_CTLVEC(RSCALPSQRT_DV)

RETURN
END SUBROUTINE DEALCTV
