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
!     ------------------------------------------------------------------

      USE YOMCVA   , ONLY : NVATRU   ,NVAFIE   ,NVAFRE   ,NVADIM   ,
     &            NOBPAC   ,NVA3D    ,NVA2D    ,VAZX     ,VAZG     ,
     &            RCOVK    ,VKAH     ,VKAR     ,VKAZ     ,VKWEI    ,
     &            SCALP    ,SCALPSQRT,SCALP_DV ,SCALPSQRT_DV       ,
     &            VBZX     ,VBZG
      USE YOM_DISTRIBUTED_VECTORS

      IMPLICIT LOGICAL(L)
#include "namcva.h"
!------------------------------------------------------

!*        1.    DEALLOCATE
!               ----------

      IF (ALLOCATED(NVA3D)) DEALLOCATE(NVA3D)
      IF (ALLOCATED(NVA2D)) DEALLOCATE(NVA2D)
      IF (ALLOCATED(VBZX )) DEALLOCATE(VBZX )
      IF (ALLOCATED(VBZG )) DEALLOCATE(VBZG )
      IF (ALLOCATED(SCALP)) DEALLOCATE(SCALP)
      IF (ALLOCATED(SCALPSQRT)) DEALLOCATE(SCALPSQRT)
      IF (ASSOCIATED(VAZX%LOCAL )) CALL DEALLOCATE_VECTOR(VAZX)
      IF (ASSOCIATED(VAZG%LOCAL )) CALL DEALLOCATE_VECTOR(VAZG)
      IF (ASSOCIATED(SCALP_DV%LOCAL)) CALL DEALLOCATE_VECTOR(SCALP_DV)
      IF (ASSOCIATED(SCALPSQRT_DV%LOCAL))
     & CALL DEALLOCATE_VECTOR(SCALPSQRT_DV)
      IF (ALLOCATED(RCOVK)) DEALLOCATE(RCOVK)
      IF (ALLOCATED(VKWEI)) DEALLOCATE(VKWEI)
      IF (ALLOCATED(VKAH )) DEALLOCATE(VKAH)
      IF (ALLOCATED(VKAR )) DEALLOCATE(VKAR)
      IF (ALLOCATED(VKAZ )) DEALLOCATE(VKAZ)

      RETURN
      END SUBROUTINE DEALCTV
