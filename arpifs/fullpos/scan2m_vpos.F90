SUBROUTINE SCAN2M_VPOS(CDCONF, &
 & PGMV,PGMVS,PGFL, &
 & PSP_SG,PSP_RR,PSD_VF,PSD_VV,PSD_XA,PSD_XR)

!****-------------------------------------------------------------------
!**** *SCAN2M_VPOS* - Fullpos grid-point space computations
!****-------------------------------------------------------------------
!     Purpose.   post-processing in grid-point space
!     --------   

!**   Interface.
!     ----------
!        *CALL* *SCAN2M_VPOS (..)

!        Explicit arguments :
!        --------------------  
!        CDCONF       : configuration of work (see doc.)
!        PGMV         : upper air GMV variables at t and t-dt.
!        PGMVS        : surface GMV variables at t and t-dt.
!        PGFL         : unified_treatment grid-point fields at t
!        PSP_..       : prognostic "surface_fields" dataflow buffers
!        PSD_..       : diagnostic "surface_fields" dataflow buffers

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
!-----------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NSPEC2   ,NPROMA   ,NGPBLKS  ,NFLEVG
USE YOMCT0   , ONLY : LELAM  ,LFPART2
USE YOMGEM   , ONLY : NGPTOT
USE YOMGC    , ONLY : YRGSGEOM ,YROROG
USE YOM_YGFL , ONLY : YGFL
USE YOMGMV   , ONLY : NDIMGMV,NDIMGMVS
USE SURFACE_FIELDS_MIX, ONLY : YSP_SGD, YSP_RRD, YSD_VFD, YSD_VVD, YSD_XAD, YSD_XRD
USE TYPE_GFLFLDS, ONLY: TYPE_IGFLFLDD,TYPE_LGFLFLDD
USE TYPE_GMVS, ONLY : TYPE_T0
USE YOMMCUF  , ONLY : RMCUFFP  ,RMCUFGP  ,NCUFNR
USE YOMOMPDIST,ONLY : GPP
USE YOMFPDIM , ONLY : NFPGT1

!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=9),INTENT(IN) :: CDCONF
REAL(KIND=JPRB) ,INTENT(INOUT), TARGET :: PGMV(NPROMA,NFLEVG,NDIMGMV,NGPBLKS)
REAL(KIND=JPRB) ,INTENT(INOUT), TARGET :: PGMVS(NPROMA,NDIMGMVS,NGPBLKS)
REAL(KIND=JPRB) ,INTENT(INOUT), TARGET :: PGFL(NPROMA,NFLEVG,YGFL%NDIM,NGPBLKS)
REAL(KIND=JPRB) ,INTENT(INOUT), TARGET :: PSP_SG(NPROMA,YSP_SGD%NDIM,NGPBLKS)
REAL(KIND=JPRB) ,INTENT(INOUT), TARGET :: PSP_RR(NPROMA,YSP_RRD%NDIM,NGPBLKS)
REAL(KIND=JPRB) ,INTENT(INOUT), TARGET :: PSD_VF(NPROMA,YSD_VFD%NDIM,NGPBLKS)
REAL(KIND=JPRB) ,INTENT(INOUT), TARGET :: PSD_VV(NPROMA,YSD_VVD%NDIM,NGPBLKS)
REAL(KIND=JPRB) ,INTENT(IN)   , TARGET :: PSD_XA(NPROMA,YSD_XAD%NLEVS,YSD_XAD%NDIM,NGPBLKS)
REAL(KIND=JPRB) ,INTENT(IN)   , TARGET :: PSD_XR(NPROMA,YSD_XRD%NLEVS,YSD_XRD%NDIM,NGPBLKS)

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTEGER(KIND=JPIM) :: IBL, IEND1, IOFF, IPCT, IST1, JKGLO, JCUFNR

TYPE(TYPE_IGFLFLDD) :: YLIN_GFL
TYPE(TYPE_LGFLFLDD) :: YLGFL
TYPE(TYPE_T0)       :: YLIN_GMV

!     ------------------------------------------------------------------

INTERFACE
#include "user_clock.h"
END INTERFACE

#include "ebipos.intfb.h"
#include "esperee.intfb.h"
#include "speree.intfb.h"
#include "vpos.intfb.h"
#include "vpos_prep.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SCAN2M_VPOS',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------


!*       2.    INITIAL GRIDPOINT COMPUTATIONS
!              ------------------------------

CALL VPOS_PREP(YLIN_GFL,YLGFL,YLIN_GMV)
IPCT=1

CALL GSTATS(8,0)

CALL GSTATS(1435,0)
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
!$OMP PARALLEL &
!$OMP&PRIVATE(JKGLO,IBL,IOFF,IST1,IEND1)

!$OMP DO SCHEDULE(DYNAMIC,1)
DO JKGLO=1,NGPTOT,NPROMA
  IBL=(JKGLO-1)/NPROMA+1
  IOFF=JKGLO
  IST1=1
  IEND1=MIN(NPROMA,NGPTOT-JKGLO+1)
  CALL VPOS(IST1,IEND1,IOFF,YGFL%NDIM,NDIMGMV,NDIMGMVS,NFPGT1,CDCONF(5:5),YLIN_GFL,YLGFL,YLIN_GMV, &
   & YRGSGEOM(IBL),YROROG(IBL), &
   & PSP_RR(1,1,IBL),PSD_VF(1,1,IBL),PSD_VV(1,1,IBL), &
   & PSD_XA(1,1,1,IBL),PSD_XR(1,1,1,IBL),PSP_SG(1,1,IBL), &
   & PGMV(1,1,1,IBL),PGMVS(1,1,IBL),PGFL(1,1,1,IBL),GPP(1,1,IBL))
ENDDO
!$OMP END DO
!$OMP END PARALLEL
IF (LFPART2 .AND. ALLOCATED(RMCUFGP)) DEALLOCATE(RMCUFGP)
CALL GSTATS(1435,1)
IF (LELAM) THEN
  CALL EBIPOS
ENDIF

CALL GSTATS(8,1)

IF (.NOT.LFPART2 .AND. ALLOCATED(RMCUFGP)) DEALLOCATE(RMCUFGP)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SCAN2M_VPOS',1,ZHOOK_HANDLE)
END SUBROUTINE SCAN2M_VPOS
