SUBROUTINE EVDUVGEO(PVOR,PDIV,PMU,PMV,PSPU,PSPV)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   ,NGPBLKS
USE YOMGEM   , ONLY : NGPTOT
USE YOMGC    , ONLY : GM
USE YOMMP    , ONLY : NBSETLEV

#ifdef DOC

!**** *EVDUVGEO*  - Compute spectral geographical wind
!                   from spectral (VOR,DIV) + mean wind

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *EVDUVGEO(PVOR,PDIV,PMU,PMV,PSPU,PSPV)

!        Explicit arguments :
!        --------------------
!           PVOR   : Spectral Vorticity
!           PDIV   : Spectral Divergence
!           PMU    : Mean wind along X axis
!           PMV    : Mean wind along Y axis
!           PSPU   : Spectral geographical wind along X axis
!           PSPV   : Spectral geographical wind along Y axis

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        R. El Khatib  *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 98-03-30 from espvduv etc.
!                   G. Radnoti 01-03-17 adjustment totranspack
!        03-05-13 R. El Khatib B-level distribution + cleanings
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE

REAL_B, INTENT(IN)  :: PVOR(:,:), PDIV(:,:), PMU(:), PMV(:)
REAL_B, INTENT(OUT) :: PSPU(:,:), PSPV(:,:)

END SUBROUTINE EVDUVGEO
