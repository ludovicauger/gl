SUBROUTINE SCAN2M_HPOS(CDCONF,PFPBUF1)

!****-------------------------------------------------------------------
!**** *SCAN2M_HPOS* - Fullpos grid-point space computations
!****-------------------------------------------------------------------
!     Purpose.   post-processing in grid-point space
!     --------   

!**   Interface.
!     ----------
!        *CALL* *SCAN2M_HPOS (..)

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
!   R. El Khatib  04-Dec-2012 Fix bounds checking issues created by recent "cleanings"
!   R. El Khatib 13-Dec-2012 Fullpos buffers reshaping
!   T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!-----------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMCT0   , ONLY : LELAM
USE YOMMP0   , ONLY : NPROC
USE YOMGEM   , ONLY : YRGEM
USE YOMGSGEOM, ONLY : YRGSGEOM
USE YOMOROG  , ONLY : YROROG
USE YOMFPG   , ONLY : LFPOSBUF
USE YOMFPDIM , ONLY : NFPBFIN
USE YOMDFPB  , ONLY : HFPBUF
USE EINT_MOD , ONLY : YRFP
USE SURFACE_FIELDS_MIX , ONLY : YRSURF

!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=1),INTENT(IN) :: CDCONF
REAL(KIND=JPRB), INTENT(OUT) :: PFPBUF1(:,:)

!     ------------------------------------------------------------------

REAL(KIND=JPRB), ALLOCATABLE :: ZFPBUF1AUX(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZPARFP1(:)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTEGER(KIND=JPIM) :: IBL, ICEND, IOFF, IOFFBL, IPCT, JKGLO, JROF, IFPCOMP, IST
INTEGER(KIND=JPIM) :: IDUMARR(2)

LOGICAL :: LLINC
LOGICAL :: LLCHECK_CLIM

!     ------------------------------------------------------------------

#include "user_clock.h"

#include "hpos.intfb.h"
#include "slcomm.intfb.h"
#include "slextpol.intfb.h"
#include "eslextpol.intfb.h"

!     ------------------------------------------------------------------

ASSOCIATE(NGPTOT_CAP=>YRGEM%NGPTOT_CAP, NGPTOT=>YRGEM%NGPTOT, &
 & NPROMA=>YRDIM%NPROMA, &
 & SD_VP=>YRSURF%SD_VP, SP_CI=>YRSURF%SP_CI, SD_VF=>YRSURF%SD_VF, &
 & SD_VD=>YRSURF%SD_VD, SD_VC=>YRSURF%SD_VC, SP_RR=>YRSURF%SP_RR, &
 & SD_VA=>YRSURF%SD_VA, SD_X2=>YRSURF%SD_X2, SD_VX=>YRSURF%SD_VX, &
 & SD_VV=>YRSURF%SD_VV, SP_SB=>YRSURF%SP_SB, SD_WS=>YRSURF%SD_WS, &
 & SP_SG=>YRSURF%SP_SG, SD_DI=>YRSURF%SD_DI)
IF (LHOOK) CALL DR_HOOK('SCAN2M_HPOS',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------
!*       1.    INITIAL SETUP, MAIN LOOP CONTROL.
!     ------------------------------------------------------------------


!*       1.1   INITIAL SETUP

LLINC=.FALSE.
LLCHECK_CLIM=(CDCONF=='P')

! Total number of grid points - ndglg*ndlon in global / ndguxg*ndlon in LAM
! used for model computations
IF (LELAM.AND.LFPOSBUF) THEN
  IFPCOMP=MIN(NGPTOT,NGPTOT_CAP)
ELSE
  IFPCOMP=NGPTOT
ENDIF

IPCT=1

!     ------------------------------------------------------------------
!*       2.    INITIAL GRIDPOINT COMPUTATIONS
!     ------------------------------------------------------------------

!*          6.2.1 NON-LAGGED PART OF COMPUTAIONS

IF (.NOT.ALLOCATED(ZPARFP1)) ALLOCATE(ZPARFP1(NFPBFIN))
ZPARFP1(:)=1.0_JPRB
CALL GSTATS(1434,0)
!$OMP PARALLEL PRIVATE(JKGLO,ICEND,IBL,IOFF,JROF,IOFFBL,ZFPBUF1AUX)
IF (.NOT.ALLOCATED(ZFPBUF1AUX)) ALLOCATE(ZFPBUF1AUX(NPROMA,NFPBFIN))
!$OMP DO SCHEDULE(DYNAMIC,1)
DO JKGLO=1,IFPCOMP,NPROMA
  ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  IBL=(JKGLO-1)/NPROMA+1
  IOFF=JKGLO
  IST=1
  CALL HPOS(CDCONF,ICEND,JKGLO,YRGSGEOM(IBL),YROROG(IBL),LLCHECK_CLIM, &
   & SP_SB(:,:,:,IBL),SP_SG(:,:,IBL),SP_RR(:,:,IBL),SP_CI(:,:,IBL),&
   & SD_WS(:,:,IBL),SD_VD(:,:,IBL),SD_VX(:,:,IBL),SD_VF(:,:,IBL),SD_VV(:,:,IBL),&
   & SD_VP(:,:,IBL),SD_VA(:,:,IBL),SD_VC(:,:,IBL),SD_X2(:,:,IBL),&
   & ZPARFP1,ZFPBUF1AUX,HFPBUF(:,:,IBL),SD_DI(:,:,1,IBL))  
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
IF (ALLOCATED(ZFPBUF1AUX)) DEALLOCATE(ZFPBUF1AUX)
!$OMP END PARALLEL
CALL GSTATS(1434,1)

!*          6.2.2 DISTRIBUTED MEMORY: COMMUNICATION BETWEEN PROCESSORS

IF (YRFP%NSLWIDE > 0) THEN

!               Buffer "FPBUF1":

  IF (NFPBFIN > 0) THEN
    IF (NPROC > 1) THEN
      CALL SLCOMM(YRFP,IDUMARR,NFPBFIN,LLINC,0,PFPBUF1)  
    ENDIF

    IF (LELAM) THEN
      CALL ESLEXTPOL(YRFP,NFPBFIN,IDUMARR,1,PFPBUF1)
    ELSE
      CALL SLEXTPOL(YRFP,NFPBFIN,IDUMARR,1,ZPARFP1,PFPBUF1)
    ENDIF        
  ENDIF

ENDIF

IF (ALLOCATED(ZPARFP1)) DEALLOCATE(ZPARFP1)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SCAN2M_HPOS',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE SCAN2M_HPOS
