SUBROUTINE EUVGEOVD(YDGEOMETRY,PSPU,PSPV,PVOR,PDIV,PMU,PMV)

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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        R. El Khatib : 04-07-22 fix OMP directive
!        A. Bogatchev 14-04-2013 NFLEVG => YOMDIMV
!        B. Bochenek (Apr 2015): Phasing: update
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMGSGEOM, ONLY : YRGSGEOM_NB

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)    :: YDGEOMETRY
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPU(:,:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPV(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVOR(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDIV(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PMU(:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PMV(:) 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZGP(YDGEOMETRY%YRDIM%NPROMA,2*YDGEOMETRY%YRDIMV%NFLEVG,YDGEOMETRY%YRDIM%NGPBLKS), &
 &  Z1SGM(YDGEOMETRY%YRDIM%NPROMA)

INTEGER(KIND=JPIM) :: ISTAU, ISTAV, IENDU, IENDV, JROF, JLEV, JBLK, IST, IEND, IKGLO
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "einv_trans.h"
#include "edir_trans.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EUVGEOVD',0,ZHOOK_HANDLE)

ASSOCIATE(NPROMA=>YDGEOMETRY%YRDIM%NPROMA, NGPBLKS=>YDGEOMETRY%YRDIM%NGPBLKS, &
 & NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG,NRESOL=>YDGEOMETRY%YRDIM%NRESOL, &
 & NGPTOT=>YDGEOMETRY%YRGEM%NGPTOT, &
 & NBSETLEV=>YDGEOMETRY%YRMP%NBSETLEV)
!     ------------------------------------------------------------------

!*       1.    COMPUTE GEOGRAPHICAL WIND
!              -------------------------

ISTAU=1
IENDU=NFLEVG
ISTAV=NFLEVG+1
IENDV=2*NFLEVG
CALL EINV_TRANS(PSPSCALAR=PSPU,KRESOL=NRESOL,KPROMA=NPROMA,KVSETSC=NBSETLEV, &
 & PGP=ZGP(:,ISTAU:IENDU,:))  
CALL EINV_TRANS(PSPSCALAR=PSPV,KRESOL=NRESOL,KPROMA=NPROMA,KVSETSC=NBSETLEV, &
 & PGP=ZGP(:,ISTAV:IENDV,:))  

!*       2.    DIVIDE GEOGRAPHICAL WIND BY MAP FACTOR
!              --------------------------------------

!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JBLK,JLEV,JROF,IKGLO,IST,IEND,Z1SGM)
DO JBLK=1,NGPBLKS
  IKGLO=(JBLK-1)*NPROMA+1
  IST =1
  IEND=MIN(NPROMA,NGPTOT-IKGLO+1)
  DO JROF=IST,IEND
    ! ky: can also be written Z1SGM(JROF)=1.0_JPRB/YRGSGEOM(IBL)%GM(JROF)
    Z1SGM(JROF)=1.0_JPRB/YRGSGEOM_NB%GM(IKGLO-1+JROF)
  ENDDO
  DO JLEV=1,2*NFLEVG
    DO JROF=IST,IEND
      ZGP(JROF,JLEV,JBLK)=ZGP(JROF,JLEV,JBLK)*Z1SGM(JROF)
    ENDDO
  ENDDO
ENDDO
!$OMP END PARALLEL DO

!*       3.    TRANSFORM REDUCED WIND TO (VOR,DIV) + MEAN WIND
!              -----------------------------------------------

CALL EDIR_TRANS(PSPVOR=PVOR,PSPDIV=PDIV,KRESOL=NRESOL,KPROMA=NPROMA,KVSETUV=NBSETLEV, &
 & PGP=ZGP,PMEANU=PMU,PMEANV=PMV)  

! ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('EUVGEOVD',1,ZHOOK_HANDLE)
END SUBROUTINE EUVGEOVD
