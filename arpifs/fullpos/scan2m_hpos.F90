SUBROUTINE SCAN2M_HPOS(YDGEOMETRY,YDSURF,YDCFU,YDXFU,YDMODEL,PCFUBUF,PXFUBUF,CDCONF,PFPBUF1)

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
!   G. Balsamo 14-Jan-2014 add lake prognostics SP_SL
!   R. El Khatib 13-Dec-2012 Fullpos buffers reshaping
!   T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!   R. El Khatib 27-Jul-2016 interpolations over C+I+E
!   R. El Khatib 20-Sep-2016 Split HPOS
!-----------------------------------------------------------------------------

USE TYPE_MODEL         , ONLY : MODEL
USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE YOMCFU             , ONLY : TCFU
USE YOMXFU             , ONLY : TXFU
USE PARKIND1           , ONLY : JPIM, JPRB
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK
USE YOMCT0             , ONLY : LELAM
USE YOMMP0             , ONLY : NPROC
USE YOMFPDIM           , ONLY : NFPBFIN
USE YOMDFPB            , ONLY : HFPBUF
USE EINT_MOD           , ONLY : YRFP

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
TYPE(TSURF)       ,INTENT(IN)    :: YDSURF
TYPE(TCFU)        ,INTENT(INOUT) :: YDCFU 
TYPE(TXFU)        ,INTENT(INOUT) :: YDXFU 
TYPE(MODEL)       ,INTENT(INOUT) :: YDMODEL
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCFUBUF(YDGEOMETRY%YRDIM%NPROMA,YDCFU%NFDCFU,YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXFUBUF(YDGEOMETRY%YRDIM%NPROMA,YDXFU%NFDXFU,YDGEOMETRY%YRDIM%NGPBLKS)
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFPBUF1(:,:)
!     ------------------------------------------------------------------
REAL(KIND=JPRB), ALLOCATABLE :: ZFPBUF1AUX(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZPARFP1(:)

REAL(KIND=JPRB) :: ZCFU(YDGEOMETRY%YRDIM%NPROMA,YDCFU%NFDCFU)
REAL(KIND=JPRB) :: ZXFU(YDGEOMETRY%YRDIM%NPROMA,YDXFU%NFDXFU)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTEGER(KIND=JPIM) :: IBL, ICEND, IOFF, IOFFBL, IPCT, JKGLO, JROF, IFPCOMP, IST
INTEGER(KIND=JPIM) :: IDUMARR(2)

LOGICAL :: LLINC

!     ------------------------------------------------------------------

#include "user_clock.h"

#include "checkinclim.intfb.h"
#include "hpos.intfb.h"
#include "hpos_dyn.intfb.h"
#include "slcomm.intfb.h"
#include "slextpol.intfb.h"
#include "eslextpol.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SCAN2M_HPOS',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM)
ASSOCIATE(NPROMA=>YDDIM%NPROMA, &
 & NGPTOT=>YDGEM%NGPTOT, NGPTOT_CAP=>YDGEM%NGPTOT_CAP, &
 & SD_SM=>YDSURF%SD_SM, SD_VA=>YDSURF%SD_VA, SD_VC=>YDSURF%SD_VC, &
 & SD_VD=>YDSURF%SD_VD, SD_VF=>YDSURF%SD_VF, SD_VP=>YDSURF%SD_VP, &
 & SD_VV=>YDSURF%SD_VV, SD_VX=>YDSURF%SD_VX, SD_WS=>YDSURF%SD_WS, &
 & SD_X2=>YDSURF%SD_X2, SP_CI=>YDSURF%SP_CI, SP_RR=>YDSURF%SP_RR, &
 & SP_SB=>YDSURF%SP_SB, SP_SG=>YDSURF%SP_SG, SP_SL=>YDSURF%SP_SL)
!     ------------------------------------------------------------------
!*       1.    INITIAL SETUP, MAIN LOOP CONTROL.
!     ------------------------------------------------------------------


!*       1.1   INITIAL SETUP

LLINC=.FALSE.

! Total number of grid points - ndglg*ndlon in global / ndguxg*ndlon in LAM
! used for model computations
IFPCOMP=NGPTOT

IPCT=1

!     ------------------------------------------------------------------
!*       2.    INITIAL GRIDPOINT COMPUTATIONS
!     ------------------------------------------------------------------

!*          6.2.1 NON-LAGGED PART OF COMPUTAIONS

IF (.NOT.ALLOCATED(ZPARFP1)) ALLOCATE(ZPARFP1(NFPBFIN))
ZPARFP1(:)=1.0_JPRB
CALL GSTATS(1434,0)
!$OMP PARALLEL PRIVATE(JKGLO,ICEND,IBL,IOFF,JROF,IOFFBL,ZFPBUF1AUX,ZXFU,ZCFU)
IF (.NOT.ALLOCATED(ZFPBUF1AUX)) ALLOCATE(ZFPBUF1AUX(NPROMA,NFPBFIN))
!$OMP DO SCHEDULE(DYNAMIC,1)
DO JKGLO=1,IFPCOMP,NPROMA
  ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  IBL=(JKGLO-1)/NPROMA+1
  IOFF=JKGLO
  IST=1
  IF (CDCONF == 'A' .OR. CDCONF == 'I') THEN
    CALL HPOS_DYN(YDGEOMETRY,ICEND,JKGLO,YDGEOMETRY%YRGSGEOM(IBL),ZPARFP1,ZFPBUF1AUX,HFPBUF(:,:,IBL))  
  ELSE
    IF (CDCONF=='P') THEN
      CALL CHECKINCLIM(NPROMA,YDSURF,ICEND,YDGEOMETRY%YROROG(IBL)%OROG,SD_VX(:,:,IBL),SD_VV(:,:,IBL))
    ENDIF
    IF (YDXFU%NFDXFU > 0) THEN
      ZXFU(:,:)=PXFUBUF(:,:,IBL)
    ELSE
      ZXFU(:,:)=HUGE(1._JPRB)
    ENDIF
    IF (CDCONF == 'P'.AND. YDCFU%NFDCFU > 0) THEN
      ZCFU(:,:)=PCFUBUF(:,:,IBL)
    ELSE
      ZCFU(:,:)=HUGE(1._JPRB)
    ENDIF
    CALL HPOS(YDGEOMETRY,YDSURF,YDCFU,YDXFU,YDMODEL,ICEND,JKGLO,&
     & SP_SB(:,:,:,IBL),SP_SG(:,:,IBL),SP_SL(:,:,IBL),SP_RR(:,:,IBL),SP_CI(:,:,IBL),&
     & SD_WS(:,:,IBL),SD_VD(:,:,IBL),SD_VX(:,:,IBL),SD_VF(:,:,IBL),SD_VV(:,:,IBL),&
     & SD_VP(:,:,IBL),SD_VA(:,:,IBL),SD_VC(:,:,IBL),SD_X2(:,:,IBL),SD_SM(:,:,:,IBL),&
     & ZCFU,ZXFU,ZPARFP1,ZFPBUF1AUX)
  ENDIF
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
      CALL ESLEXTPOL(YDGEOMETRY,YRFP,NFPBFIN,IDUMARR,1,PFPBUF1)
    ELSE
      CALL SLEXTPOL(YDGEOMETRY%YRDIM,YRFP,NFPBFIN,IDUMARR,1,ZPARFP1,PFPBUF1)
    ENDIF        
  ENDIF

ENDIF

IF (ALLOCATED(ZPARFP1)) DEALLOCATE(ZPARFP1)

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SCAN2M_HPOS',1,ZHOOK_HANDLE)
END SUBROUTINE SCAN2M_HPOS
