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
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCVA   , ONLY : NVA3D    ,NVA2D    ,VAZX     ,VAZG     ,&
            &SCALP    ,SCALPSQRT,SCALP_DV ,SCALPSQRT_DV      ,&
            &RSCALPSQRT_DV
USE YOM_DISTRIBUTED_VECTORS


IMPLICIT NONE

!------------------------------------------------------

!*        1.    DEALLOCATE
!               ----------

IF (ALLOCATED(NVA3D)) DEALLOCATE(NVA3D)
IF (ALLOCATED(NVA2D)) DEALLOCATE(NVA2D)
IF (ALLOCATED(SCALP)) DEALLOCATE(SCALP)
IF (ALLOCATED(SCALPSQRT)) DEALLOCATE(SCALPSQRT)
IF (ASSOCIATED(VAZX%LOCAL )) CALL DEALLOCATE_VECTOR(VAZX)
IF (ASSOCIATED(VAZG%LOCAL )) CALL DEALLOCATE_VECTOR(VAZG)
IF (ASSOCIATED(SCALP_DV%LOCAL)) CALL DEALLOCATE_VECTOR(SCALP_DV)
IF (ASSOCIATED(SCALPSQRT_DV%LOCAL))CALL DEALLOCATE_VECTOR(SCALPSQRT_DV)
IF (ASSOCIATED(RSCALPSQRT_DV%LOCAL))CALL DEALLOCATE_VECTOR(RSCALPSQRT_DV)

RETURN
END SUBROUTINE DEALCTV
