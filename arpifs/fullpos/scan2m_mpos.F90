SUBROUTINE SCAN2M_MPOS(YDGEOMETRY,YDGMV,YDGFL,YDSURF,YDXFU,YDMODEL,CDVCONF,CDHCONF,PFPBUF1)

!****-------------------------------------------------------------------
!**** *SCAN2M_MPOS* - Fullpos grid-point space computations
!****-------------------------------------------------------------------
!     Purpose.   post-processing in grid-point space
!     --------   

!**   Interface.
!     ----------
!        *CALL* *SCAN2M_MPOS (..)

!        Explicit arguments :  
!        --------------------  
!           CDVCONF - configuration of work for vertical part
!           CDHCONF - configuration of work for horizontal part
!           PFPBUF1 - horizontal halos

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
!   R. El Khatib  04-Dec-2012 Fix bounds checking issues created by recent "cleanings"
!   T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!   O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!   R. El Khatib 27-Jul-2016 interpolations over C+I+E + optimize
!-----------------------------------------------------------------------------

USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE YOMGMV             , ONLY : TGMV
USE YOMGFL             , ONLY : TGFL
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE YOMXFU             , ONLY : TXFU
USE TYPE_MODEL         , ONLY : MODEL
USE PARKIND1           , ONLY : JPIM, JPRB
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK
USE YOMCT0             , ONLY : LELAM
USE YOMMP0             , ONLY : NPROC
USE TYPE_GFLFLDS       , ONLY : TYPE_IGFLFLDD, TYPE_LGFLFLDD
USE TYPE_GMVS          , ONLY : TYPE_T0
USE YOMMCUF            , ONLY : RMCUFFP, RMCUFGP, NCUFNR
USE YOMFPDIM           , ONLY : NFPBFIN, NFPAUXB
USE EINT_MOD           , ONLY : YRFP

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)  ,INTENT(IN)    :: YDGEOMETRY
TYPE(TGMV)      ,INTENT(IN)    :: YDGMV
TYPE(TGFL)      ,INTENT(IN)    :: YDGFL
TYPE(TSURF)     ,INTENT(IN)    :: YDSURF
TYPE(TXFU)      ,INTENT(INOUT) :: YDXFU
TYPE(MODEL)     ,INTENT(INOUT) :: YDMODEL
CHARACTER(LEN=1),INTENT(IN)    :: CDVCONF
CHARACTER(LEN=1),INTENT(IN)    :: CDHCONF
REAL(KIND=JPRB) ,INTENT(OUT)   :: PFPBUF1(:,:)
!     ------------------------------------------------------------------
REAL(KIND=JPRB) :: ZAUX(YDGEOMETRY%YRDIM%NPROMA,NFPAUXB)
REAL(KIND=JPRB) :: ZPARFP1(NFPBFIN)
REAL(KIND=JPRB) :: ZFPBUF1AUX(YDGEOMETRY%YRDIM%NPROMA,NFPBFIN)

INTEGER(KIND=JPIM) :: IBL, IOFF, IPCT, IST1, JKGLO, JCUFNR
INTEGER(KIND=JPIM) :: ICEND, IOFFBL, JROF, IFPCOMP
INTEGER(KIND=JPIM) :: IDUMARR(2)

LOGICAL :: LLINC

TYPE(TYPE_IGFLFLDD) :: YLIN_GFL
TYPE(TYPE_LGFLFLDD) :: YLGFL
TYPE(TYPE_T0)       :: YLIN_GMV

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!     ------------------------------------------------------------------

#include "user_clock.h"

#include "esperee.intfb.h"
#include "speree.intfb.h"
#include "vpos.intfb.h"
#include "vpos_prep.intfb.h"
#include "hpos_dyn.intfb.h"
#include "slcomm.intfb.h"
#include "slextpol.intfb.h"
#include "eslextpol.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SCAN2M_MPOS',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM, &
  & YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, YGFL=>YDMODEL%YRML_GCONF%YGFL)
ASSOCIATE(NDIM=>YGFL%NDIM, &
 & NPROMA=>YDDIM%NPROMA, NSPEC2=>YDDIM%NSPEC2, &
 & NGPTOT=>YDGEM%NGPTOT, NGPTOT_CAP=>YDGEM%NGPTOT_CAP, &
 & GFL=>YDGFL%GFL, &
 & GMV=>YDGMV%GMV, GMVS=>YDGMV%GMVS, NDIMGMV=>YDGMV%NDIMGMV, &
 & NDIMGMVS=>YDGMV%NDIMGMVS)
!*       2.    INITIAL GRIDPOINT COMPUTATIONS
!              ------------------------------

CALL VPOS_PREP(YDGMV,YGFL,YLIN_GFL,YLGFL,YLIN_GMV)
IPCT=1
IST1=1
LLINC=.FALSE.
! Total number of grid points - ndglg*ndlon in global / ndguxg*ndlon in LAM
! used for model computations
IFPCOMP=NGPTOT
IF (NFPBFIN > 0) ZPARFP1(:)=1.0_JPRB

!     ------------------------------------------------------------------

IF (.NOT. ALLOCATED(RMCUFGP)) ALLOCATE(RMCUFGP(NGPTOT,MAX(1,NCUFNR)))
RMCUFGP(:,:)=0._JPRB
DO JCUFNR=1,NCUFNR
  IF (LELAM) THEN
    CALL ESPEREE(YDGEOMETRY,1,1,RMCUFFP(1:NSPEC2,0,JCUFNR),RMCUFGP(1:NGPTOT,JCUFNR))
  ELSE
    CALL SPEREE(YDGEOMETRY,1,1,RMCUFFP(1:NSPEC2,0,JCUFNR),RMCUFGP(1:NGPTOT,JCUFNR))
  ENDIF
ENDDO
!$OMP PARALLEL PRIVATE(JKGLO,ICEND,IBL,IOFF,JROF,IOFFBL,ZFPBUF1AUX,ZAUX)
!$OMP DO SCHEDULE(DYNAMIC,1)
DO JKGLO=1,NGPTOT,NPROMA
  IBL=(JKGLO-1)/NPROMA+1
  IOFF=JKGLO
  ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  CALL VPOS(YDGEOMETRY,YDSURF,YDXFU,YDMODEL%YRML_GCONF,YDMODEL%YRML_DYN%YRDYN,YDMODEL%YRML_PHY_MF,IST1,ICEND, &
   & IOFF,NDIM,NDIMGMV,NDIMGMVS,CDVCONF,YLIN_GFL,YLGFL,YLIN_GMV,&
   & GMV(:,:,:,IBL),GMVS(:,:,IBL),GFL(:,:,:,IBL),ZAUX)
  CALL HPOS_DYN(YDGEOMETRY,ICEND,JKGLO,YDGEOMETRY%YRGSGEOM(IBL),ZPARFP1,ZFPBUF1AUX,ZAUX)
  IF (NFPBFIN > 0) THEN
    IF (YRFP%NSLWIDE > 0) THEN
!DIR$ PREFERVECTOR
!DIR$ IVDEP
!DIR$ NOINTERCHANGE
      DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,IFPCOMP)
        PFPBUF1(YRFP%NSLCORE(JROF),:)=ZFPBUF1AUX(JROF-JKGLO+1,:)
      ENDDO
    ELSE
      IOFFBL=(IBL-1)*NPROMA
      DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,IFPCOMP)
        PFPBUF1(IOFFBL+JROF-JKGLO+1,:)=ZFPBUF1AUX(JROF-JKGLO+1,:)
      ENDDO
    ENDIF
  ENDIF
ENDDO
!$OMP END DO
!$OMP END PARALLEL

IF (ALLOCATED(RMCUFGP)) DEALLOCATE(RMCUFGP)

!*          6.2.1 NON-LAGGED PART OF COMPUTAIONS


!*          6.2.2 DISTRIBUTED MEMORY: COMMUNICATION BETWEEN PROCESSORS

IF (YRFP%NSLWIDE > 0) THEN

!               Buffer "FPBUF1":

  IF (NFPBFIN > 0) THEN
    IF (NPROC > 1) THEN
      CALL SLCOMM(YRFP,IDUMARR,NFPBFIN,LLINC,0,PFPBUF1)
    ENDIF

    IF (LELAM) THEN
      CALL ESLEXTPOL(YDGEOMETRY,YRFP,NFPBFIN,IDUMARR,1,PFPBUF1)
    ELSE
      CALL SLEXTPOL(YDGEOMETRY%YRDIM,YRFP,NFPBFIN,IDUMARR,1,ZPARFP1,PFPBUF1)
    ENDIF    
  ENDIF

ENDIF

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SCAN2M_MPOS',1,ZHOOK_HANDLE)
END SUBROUTINE SCAN2M_MPOS
