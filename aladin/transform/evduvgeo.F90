SUBROUTINE EVDUVGEO(YDGEOMETRY,PVOR,PDIV,PMU,PMV,PSPU,PSPV)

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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        A.Bogatchev 14-04-2013 NFLEVG => YODIMV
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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVOR(:,:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIV(:,:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMU(:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMV(:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPU(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPV(:,:) 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZGP(YDGEOMETRY%YRDIM%NPROMA,2*YDGEOMETRY%YRDIMV%NFLEVG,YDGEOMETRY%YRDIM%NGPBLKS)

INTEGER(KIND=JPIM) :: ISTAU, ISTAV, IENDU, IENDV, JROF, JLEV, JBLK, IST, IEND, IKGLO
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "einv_trans.h"
#include "edir_trans.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EVDUVGEO',0,ZHOOK_HANDLE)

ASSOCIATE(NPROMA=>YDGEOMETRY%YRDIM%NPROMA, NGPBLKS=>YDGEOMETRY%YRDIM%NGPBLKS, &
 & NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG,NRESOL=>YDGEOMETRY%YRDIM%NRESOL, &
 & NGPTOT=>YDGEOMETRY%YRGEM%NGPTOT, &
 & NBSETLEV=>YDGEOMETRY%YRMP%NBSETLEV)
!     ------------------------------------------------------------------

!*       1.    TRANSFORM (VOR,DIV) + MEAN WIND TO REDUCED WIND
!              -----------------------------------------------

CALL EINV_TRANS(PSPVOR=PVOR,PSPDIV=PDIV,KRESOL=NRESOL,KPROMA=NPROMA,KVSETUV=NBSETLEV, &
 & PGP=ZGP,PMEANU=PMU,PMEANV=PMV)  

!*       2.    MULTIPLY REDUCED WIND BY MAP FACTOR
!              -----------------------------------

!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JBLK,JLEV,JROF,IKGLO,IST,IEND)
DO JBLK=1,NGPBLKS
  IKGLO=(JBLK-1)*NPROMA+1
  IST =1
  IEND=MIN(NPROMA,NGPTOT-IKGLO+1)
  DO JLEV=1,2*NFLEVG
    DO JROF=IST,IEND
      ! ky: can also be written ZGP(JROF,JLEV,JBLK)=ZGP(JROF,JLEV,JBLK)*YRGSGEOM(IBL)%GM(JROF)
      ZGP(JROF,JLEV,JBLK)=ZGP(JROF,JLEV,JBLK)*YRGSGEOM_NB%GM(IKGLO-1+JROF)
    ENDDO
  ENDDO
ENDDO
!$OMP END PARALLEL DO

!*       3.    COMPUTE SPECTRAL GEOGRAPHICAL WIND
!              ----------------------------------

ISTAU=1
IENDU=NFLEVG
ISTAV=NFLEVG+1
IENDV=2*NFLEVG
CALL EDIR_TRANS(PSPSCALAR=PSPU,KRESOL=NRESOL,KPROMA=NPROMA,KVSETSC=NBSETLEV, &
 & PGP=ZGP(:,ISTAU:IENDU,:))  
CALL EDIR_TRANS(PSPSCALAR=PSPV,KRESOL=NRESOL,KPROMA=NPROMA,KVSETSC=NBSETLEV, &
 & PGP=ZGP(:,ISTAV:IENDV,:))  

! ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('EVDUVGEO',1,ZHOOK_HANDLE)
END SUBROUTINE EVDUVGEO
