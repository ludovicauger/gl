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

USE YOMCVA, ONLY: VAZX     ,VAZG     ,&
                & SCALP_DV, RSCALP_DV, SCALPSQRT_DV, RSCALPSQRT_DV
USE MODEL_ERROR, ONLY: SPMODERR, ERRMMN2D, ERRMMN3D, GPMODERR
USE ESTIM_PARAM, ONLY: ESTPARAM, EPARAMMN
USE SPECTRAL_FIELDS
USE CONTROL_VECTORS

IMPLICIT NONE

!------------------------------------------------------

!*        1.    DEALLOCATE
!               ----------

CALL DEALLOCATE_CTLVEC(VAZX)
CALL DEALLOCATE_CTLVEC(VAZG)
CALL DEALLOCATE_CTLVEC(SCALP_DV)
CALL DEALLOCATE_CTLVEC(RSCALP_DV)
CALL DEALLOCATE_CTLVEC(SCALPSQRT_DV)
CALL DEALLOCATE_CTLVEC(RSCALPSQRT_DV)
CALL DEALLOCATE_SPEC(SPMODERR)
IF (ALLOCATED(GPMODERR)) DEALLOCATE(GPMODERR)
IF (ALLOCATED(ERRMMN2D)) DEALLOCATE(ERRMMN2D)
IF (ALLOCATED(ERRMMN3D)) DEALLOCATE(ERRMMN3D)
IF (ALLOCATED(ESTPARAM)) DEALLOCATE(ESTPARAM)
IF (ALLOCATED(EPARAMMN)) DEALLOCATE(EPARAMMN)

RETURN
END SUBROUTINE DEALCTV
