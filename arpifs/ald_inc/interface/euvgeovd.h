SUBROUTINE EUVGEOVD(PSPU,PSPV,PVOR,PDIV,PMU,PMV)


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   ,NGPBLKS
USE YOMGEM   , ONLY : NGPTOT
USE YOMGC    , ONLY : GM
USE YOMMP    , ONLY : NBSETLEV

#ifdef DOC

!**** *EUVGEOVD*  - Compute spectral (VOR,DIV) + mean wind
!                   from spectral geographical wind
!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *EUVGEOVD(PSPU,PSPV,PVOR,PDIV,PMU,PMV)

!        Explicit arguments :
!        --------------------
!           PSPU   : Spectral geographical wind along X axis
!           PSPV   : Spectral geographical wind along Y axis
!           PVOR   : Spectral Vorticity
!           PDIV   : Spectral Divergence
!           PMU    : Mean wind along X axis
!           PMV    : Mean wind along Y axis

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
!        Original : 98-03-30 from espuvvd etc.
!                   01-03-11 G. Radnoti transpack+remove LMESSP
!        03-05-13 R. El Khatib B-level distribution + cleanings
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE

REAL(KIND=JPRB), INTENT(IN)  :: PSPU(:,:), PSPV(:,:)
REAL(KIND=JPRB), INTENT(OUT) :: PVOR(:,:), PDIV(:,:), PMU(:), PMV(:)

END SUBROUTINE EUVGEOVD
