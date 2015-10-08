SUBROUTINE SCAN2M_VPOS(YDGEOMETRY,YDFIELDS,CDCONF)

!****-------------------------------------------------------------------
!**** *SCAN2M_VPOS* - Fullpos grid-point space computations
!****-------------------------------------------------------------------
!     Purpose.   post-processing in grid-point space
!     --------   

!**   Interface.
!     ----------
!        *CALL* *SCAN2M_VPOS (..)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------  

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   See includes below.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Ryad El Khatib *Meteo-France* 

! Modifications
! -------------
!   original 18-Jul-2012 from SCAN2M
!      R. El Khatib 13-Dec-2012 Fullpos buffers reshaping
!      T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!      R. El Khatib & D. Salmond Remove extra GSTATS calls.
!      R. El Khatib 04-Aug-2014 Pruning of the conf. 927/928
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!-----------------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LELAM
USE YOMGSGEOM, ONLY : YRGSGEOM
USE YOMOROG  , ONLY : YROROG
USE YOM_YGFL , ONLY : YGFL
USE TYPE_GFLFLDS, ONLY: TYPE_IGFLFLDD, TYPE_LGFLFLDD
USE TYPE_GMVS, ONLY : TYPE_T0
USE YOMMCUF  , ONLY : RMCUFFP, RMCUFGP ,NCUFNR
USE YOMFPDIM , ONLY : NFPAUXB
USE YOMDFPB  , ONLY : HFPBUF

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)  :: YDGEOMETRY
TYPE(FIELDS), INTENT(INOUT) :: YDFIELDS
CHARACTER(LEN=1),INTENT(IN) :: CDCONF
!     ------------------------------------------------------------------
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTEGER(KIND=JPIM) :: IBL, IEND1, IOFF, IPCT, IST1, JKGLO, JCUFNR

TYPE(TYPE_IGFLFLDD) :: YLIN_GFL
TYPE(TYPE_LGFLFLDD) :: YLGFL
TYPE(TYPE_T0)       :: YLIN_GMV

!     ------------------------------------------------------------------

#include "user_clock.h"

#include "ebipos.intfb.h"
#include "esperee.intfb.h"
#include "speree.intfb.h"
#include "vpos.intfb.h"
#include "vpos_prep.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SCAN2M_VPOS',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, YDSURF=>YDFIELDS%YRSURF, YDDIM=>YDGEOMETRY%YRDIM, &
  & YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NDIM=>YGFL%NDIM, &
 & NPROMA=>YDDIM%NPROMA, NSPEC2=>YDDIM%NSPEC2, &
 & NGPTOT=>YDGEM%NGPTOT, &
 & GFL=>YDGFL%GFL, &
 & GMV=>YDGMV%GMV, GMVS=>YDGMV%GMVS, NDIMGMV=>YDGMV%NDIMGMV, &
 & NDIMGMVS=>YDGMV%NDIMGMVS)


!*       2.    INITIAL GRIDPOINT COMPUTATIONS
!              ------------------------------

CALL VPOS_PREP(YDFIELDS%YRGMV,YLIN_GFL,YLGFL,YLIN_GMV)
IPCT=1

IF (.NOT. ALLOCATED(RMCUFGP)) ALLOCATE(RMCUFGP(NGPTOT,MAX(1,NCUFNR)))
RMCUFGP(:,:)=0._JPRB
DO JCUFNR=1,NCUFNR
  IF (LELAM) THEN
    CALL ESPEREE(YDGEOMETRY,1,1,RMCUFFP(1:NSPEC2,0,JCUFNR),RMCUFGP(1:NGPTOT,JCUFNR))
  ELSE
    CALL SPEREE(YDGEOMETRY,1,1,RMCUFFP(1:NSPEC2,0,JCUFNR),RMCUFGP(1:NGPTOT,JCUFNR))
  ENDIF
ENDDO

!$OMP PARALLEL PRIVATE(JKGLO,IBL,IOFF,IST1,IEND1)
!$OMP DO SCHEDULE(DYNAMIC,1)
DO JKGLO=1,NGPTOT,NPROMA
  IBL=(JKGLO-1)/NPROMA+1
  IOFF=JKGLO
  IST1=1
  IEND1=MIN(NPROMA,NGPTOT-JKGLO+1)
  CALL VPOS(YDGEOMETRY,YDFIELDS%YRSURF,IST1,IEND1,IOFF,NDIM,NDIMGMV,NDIMGMVS,CDCONF,YLIN_GFL,YLGFL,YLIN_GMV,&
   & YRGSGEOM(IBL),YROROG(IBL),GMV(:,:,:,IBL),GMVS(:,:,IBL),GFL(:,:,:,IBL),HFPBUF(:,:,IBL))
ENDDO
!$OMP END DO
!$OMP END PARALLEL
IF (LELAM) THEN
  CALL EBIPOS(YDGEOMETRY)
ENDIF

IF (ALLOCATED(RMCUFGP)) DEALLOCATE(RMCUFGP)

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SCAN2M_VPOS',1,ZHOOK_HANDLE)
END SUBROUTINE SCAN2M_VPOS
