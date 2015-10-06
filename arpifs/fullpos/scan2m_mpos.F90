SUBROUTINE SCAN2M_MPOS(YDGEOMETRY,YDFIELDS,CDVCONF,CDHCONF,PFPBUF1)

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
!   O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!-----------------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LELAM
USE YOMMP0   , ONLY : NPROC
USE YOMGSGEOM, ONLY : YRGSGEOM
USE YOMOROG  , ONLY : YROROG
USE YOM_YGFL , ONLY : YGFL
USE TYPE_GFLFLDS, ONLY: TYPE_IGFLFLDD, TYPE_LGFLFLDD
USE TYPE_GMVS, ONLY : TYPE_T0
USE YOMMCUF  , ONLY : RMCUFFP, RMCUFGP, NCUFNR
USE YOMFPG   , ONLY : LFPOSBUF
USE YOMFPDIM , ONLY : NFPBFIN, NFPAUXB
USE EINT_MOD , ONLY : YRFP

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)  :: YDGEOMETRY
TYPE(FIELDS), INTENT(INOUT) :: YDFIELDS
CHARACTER(LEN=1),INTENT(IN) :: CDVCONF
CHARACTER(LEN=1),INTENT(IN) :: CDHCONF
REAL(KIND=JPRB), INTENT(OUT) :: PFPBUF1(:,:)
!     ------------------------------------------------------------------
REAL(KIND=JPRB) :: ZAUX(YDGEOMETRY%YRDIM%NPROMA,NFPAUXB)
REAL(KIND=JPRB) :: ZPARFP1(NFPBFIN)
REAL(KIND=JPRB) :: ZFPBUF1AUX(YDGEOMETRY%YRDIM%NPROMA,NFPBFIN)

INTEGER(KIND=JPIM) :: IBL, IOFF, IPCT, IST1, JKGLO, JCUFNR
INTEGER(KIND=JPIM) :: ICEND, IOFFBL, JROF, IFPCOMP
INTEGER(KIND=JPIM) :: IDUMARR(2)

LOGICAL :: LLINC
LOGICAL :: LLCHECK_CLIM=.FALSE.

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
#include "hpos.intfb.h"
#include "slcomm.intfb.h"
#include "slextpol.intfb.h"
#include "eslextpol.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SCAN2M_MPOS',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, YDSURF=>YDFIELDS%YRSURF, YDDIM=>YDGEOMETRY%YRDIM, &
  & YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NDIM=>YGFL%NDIM, &
 & NPROMA=>YDDIM%NPROMA, NSPEC2=>YDDIM%NSPEC2, &
 & NGPTOT=>YDGEM%NGPTOT, NGPTOT_CAP=>YDGEM%NGPTOT_CAP, &
 & GFL=>YDGFL%GFL, &
 & GMV=>YDGMV%GMV, GMVS=>YDGMV%GMVS, NDIMGMV=>YDGMV%NDIMGMV, &
 & NDIMGMVS=>YDGMV%NDIMGMVS, &
 & SD_VA=>YDSURF%SD_VA, SD_VC=>YDSURF%SD_VC, SD_VD=>YDSURF%SD_VD, &
 & SD_VF=>YDSURF%SD_VF, SD_VP=>YDSURF%SD_VP, SD_VV=>YDSURF%SD_VV, &
 & SD_VX=>YDSURF%SD_VX, SD_WS=>YDSURF%SD_WS, SD_X2=>YDSURF%SD_X2, &
 & SP_CI=>YDSURF%SP_CI, SP_RR=>YDSURF%SP_RR, SP_SB=>YDSURF%SP_SB, &
 & SP_SG=>YDSURF%SP_SG, SP_SL=>YDSURF%SP_SL)


!*       2.    INITIAL GRIDPOINT COMPUTATIONS
!              ------------------------------

CALL VPOS_PREP(YDFIELDS%YRGMV,YLIN_GFL,YLGFL,YLIN_GMV)
IPCT=1
IST1=1
LLINC=.FALSE.
! Total number of grid points - ndglg*ndlon in global / ndguxg*ndlon in LAM
! used for model computations
IF (LELAM.AND.LFPOSBUF) THEN
  IFPCOMP=MIN(NGPTOT,NGPTOT_CAP)
ELSE
  IFPCOMP=NGPTOT
ENDIF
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
  CALL VPOS(YDGEOMETRY,YDFIELDS%YRSURF,IST1,ICEND,IOFF,NDIM,NDIMGMV,NDIMGMVS,CDVCONF,YLIN_GFL,YLGFL,YLIN_GMV,&
   & YRGSGEOM(IBL),YROROG(IBL),GMV(:,:,:,IBL),GMVS(:,:,IBL),GFL(:,:,:,IBL),ZAUX)
  CALL HPOS(YDGEOMETRY,YDFIELDS%YRSURF,CDHCONF,ICEND,JKGLO,YRGSGEOM(IBL),YROROG(IBL),LLCHECK_CLIM,&
   & SP_SB(:,:,:,IBL),SP_SG(:,:,IBL),SP_SL(:,:,IBL),SP_RR(:,:,IBL),SP_CI(:,:,IBL),&
   & SD_WS(:,:,IBL),SD_VD(:,:,IBL),SD_VX(:,:,IBL),SD_VF(:,:,IBL),SD_VV(:,:,IBL),&
   & SD_VP(:,:,IBL),SD_VA(:,:,IBL),SD_VC(:,:,IBL),SD_X2(:,:,IBL),&
   & ZPARFP1,ZFPBUF1AUX,ZAUX)  
  IF (NFPBFIN > 0) THEN
    IF (YRFP%NSLWIDE > 0) THEN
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
      CALL ESLEXTPOL(YDDIM,YRFP,NFPBFIN,IDUMARR,1,PFPBUF1)
    ELSE
      CALL SLEXTPOL(YDDIM,YRFP,NFPBFIN,IDUMARR,1,ZPARFP1,PFPBUF1)
    ENDIF    
  ENDIF

ENDIF

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SCAN2M_MPOS',1,ZHOOK_HANDLE)
END SUBROUTINE SCAN2M_MPOS
