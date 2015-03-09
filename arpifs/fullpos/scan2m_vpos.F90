SUBROUTINE SCAN2M_VPOS(CDCONF)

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
!-----------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMCT0   , ONLY : LELAM, LFPART2
USE YOMGEM   , ONLY : YRGEM
USE YOMGSGEOM, ONLY : YRGSGEOM
USE YOMOROG  , ONLY : YROROG
USE YOMGFL   , ONLY : YRGFL
USE YOM_YGFL , ONLY : YGFL
USE YOMGMV   , ONLY : YRGMV
USE TYPE_GFLFLDS, ONLY: TYPE_IGFLFLDD, TYPE_LGFLFLDD
USE TYPE_GMVS, ONLY : TYPE_T0
USE YOMMCUF  , ONLY : RMCUFFP, RMCUFGP ,NCUFNR
USE YOMFPDIM , ONLY : NFPAUXB
USE YOMDFPB  , ONLY : HFPBUF

!     ------------------------------------------------------------------

IMPLICIT NONE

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
ASSOCIATE(NDIM=>YGFL%NDIM, &
 & NPROMA=>YRDIM%NPROMA, NSPEC2=>YRDIM%NSPEC2, &
 & NGPTOT=>YRGEM%NGPTOT, &
 & GFL=>YRGFL%GFL, &
 & GMV=>YRGMV%GMV, GMVS=>YRGMV%GMVS, NDIMGMV=>YRGMV%NDIMGMV, &
 & NDIMGMVS=>YRGMV%NDIMGMVS)


!*       2.    INITIAL GRIDPOINT COMPUTATIONS
!              ------------------------------

CALL VPOS_PREP(YLIN_GFL,YLGFL,YLIN_GMV)
IPCT=1

IF (.NOT. LFPART2)   THEN
  IF (.NOT. ALLOCATED(RMCUFGP)) ALLOCATE(RMCUFGP(NGPTOT,MAX(1,NCUFNR)))
  RMCUFGP(:,:)=0._JPRB
  DO JCUFNR=1,NCUFNR
    IF (LELAM) THEN
      CALL ESPEREE(1,1,RMCUFFP(1:NSPEC2,0,JCUFNR),RMCUFGP(1:NGPTOT,JCUFNR))
    ELSE
      CALL SPEREE(1,1,RMCUFFP(1:NSPEC2,0,JCUFNR),RMCUFGP(1:NGPTOT,JCUFNR))
    ENDIF
  ENDDO
ENDIF

!$OMP PARALLEL PRIVATE(JKGLO,IBL,IOFF,IST1,IEND1)
!$OMP DO SCHEDULE(DYNAMIC,1)
DO JKGLO=1,NGPTOT,NPROMA
  IBL=(JKGLO-1)/NPROMA+1
  IOFF=JKGLO
  IST1=1
  IEND1=MIN(NPROMA,NGPTOT-JKGLO+1)
  CALL VPOS(IST1,IEND1,IOFF,NDIM,NDIMGMV,NDIMGMVS,CDCONF,YLIN_GFL,YLGFL,YLIN_GMV, &
   & YRGSGEOM(IBL),YROROG(IBL),GMV(:,:,:,IBL),GMVS(:,:,IBL),GFL(:,:,:,IBL),HFPBUF(:,:,IBL))
ENDDO
!$OMP END DO
!$OMP END PARALLEL
IF (LFPART2 .AND. ALLOCATED(RMCUFGP)) DEALLOCATE(RMCUFGP)
IF (LELAM) THEN
  CALL EBIPOS
ENDIF

IF (.NOT.LFPART2 .AND. ALLOCATED(RMCUFGP)) DEALLOCATE(RMCUFGP)

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SCAN2M_VPOS',1,ZHOOK_HANDLE)
END SUBROUTINE SCAN2M_VPOS
