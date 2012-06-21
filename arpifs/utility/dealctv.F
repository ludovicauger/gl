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
     &            SCALP    ,SCALPSQRT

      IMPLICIT LOGICAL(L)
#include "namcva.h"
!------------------------------------------------------

!*        1.    DEALLOCATE
!               ----------

      IF (ALLOCATED(NVA3D)) DEALLOCATE(NVA3D)
      IF (ALLOCATED(NVA2D)) DEALLOCATE(NVA2D)
      IF (ALLOCATED(VAZX )) DEALLOCATE(VAZX)
      IF (ALLOCATED(VAZG )) DEALLOCATE(VAZG)
      IF (ALLOCATED(SCALP)) DEALLOCATE(SCALP)
      IF (ALLOCATED(SCALPSQRT)) DEALLOCATE(SCALPSQRT)
      IF (ALLOCATED(RCOVK)) DEALLOCATE(RCOVK)
      IF (ALLOCATED(VKWEI)) DEALLOCATE(VKWEI)
      IF (ALLOCATED(VKAH )) DEALLOCATE(VKAH)
      IF (ALLOCATED(VKAR )) DEALLOCATE(VKAR)
      IF (ALLOCATED(VKAZ )) DEALLOCATE(VKAZ)

      RETURN
      END SUBROUTINE DEALCTV
