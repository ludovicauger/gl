SUBROUTINE EUVGEOVD(PSPU,PSPV,PVOR,PDIV,PMU,PMV)


#include "tsmbkind.h"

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

REAL_B, INTENT(IN)  :: PSPU(:,:), PSPV(:,:)
REAL_B, INTENT(OUT) :: PVOR(:,:), PDIV(:,:), PMU(:), PMV(:)

! === END OF INTERFACE BLOCK ===

REAL_B :: ZGP(NPROMA,2*NFLEVG,NGPBLKS), Z1SGM(NPROMA)

INTEGER_M :: ISTAU, ISTAV, IENDU, IENDV, JROF, JLEV, JBLK, IST, IEND, IKGLO


INTERFACE
#include "einv_trans.h"
#include "edir_trans.h"
END INTERFACE

!      -----------------------------------------------------------

!*       1.    COMPUTE GEOGRAPHICAL WIND
!              -------------------------

ISTAU=1
IENDU=NFLEVG
ISTAV=NFLEVG+1
IENDV=2*NFLEVG
CALL EINV_TRANS(PSPSCALAR=PSPU,KPROMA=NPROMA,KVSETSC=NBSETLEV, &
 & PGP=ZGP(:,ISTAU:IENDU,:))
CALL EINV_TRANS(PSPSCALAR=PSPV,KPROMA=NPROMA,KVSETSC=NBSETLEV, &
 & PGP=ZGP(:,ISTAV:IENDV,:))


!*       2.    DIVIDE GEOGRAPHICAL WIND BY MAP FACTOR
!              --------------------------------------

!$OMP PARALLEL PRIVATE(JBLK,JLEV,JROF,IKGLO,IST,IEND)
!$OMP DO
DO JBLK=1,NGPBLKS
  IKGLO=(JBLK-1)*NPROMA+1
  IST =1
  IEND=MIN(NPROMA,NGPTOT-IKGLO+1)
  DO JROF=IST,IEND
    Z1SGM(JROF)=_ONE_/GM(IKGLO-1+JROF)
  ENDDO
  DO JLEV=1,2*NFLEVG
    DO JROF=IST,IEND
      ZGP(JROF,JLEV,JBLK)=ZGP(JROF,JLEV,JBLK)*Z1SGM(JROF)
    ENDDO
  ENDDO
ENDDO
!$OMP END DO
!$OMP END PARALLEL


!*       3.    TRANSFORM REDUCED WIND TO (VOR,DIV) + MEAN WIND
!              -----------------------------------------------

CALL EDIR_TRANS(PSPVOR=PVOR,PSPDIV=PDIV,KPROMA=NPROMA,KVSETUV=NBSETLEV, &
 & PGP=ZGP,PMEANU=PMU,PMEANV=PMV)

! ------------------------------------------------------------------

RETURN
END SUBROUTINE EUVGEOVD
