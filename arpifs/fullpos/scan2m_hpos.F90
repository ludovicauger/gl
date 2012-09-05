SUBROUTINE SCAN2M_HPOS(CDCONF, &
 & PSP_SB,PSP_SG,PSP_RR,PSP_CI,PSD_WS,PSD_VD,PSD_VX,&
 & PSD_VF,PSD_VV,PSD_VP,PSD_VA,PSD_VC,PSD_X2)

!****-------------------------------------------------------------------
!**** *SCAN2M_HPOS* - Fullpos grid-point space computations
!****-------------------------------------------------------------------
!     Purpose.   post-processing in grid-point space
!     --------   

!**   Interface.
!     ----------
!        *CALL* *SCAN2M_HPOS (..)

!        Explicit arguments :
!        --------------------  
!        CDCONF       : configuration of work (see doc.)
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

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK    ,DR_HOOK
USE YOMDIM   , ONLY : NDGLG    ,NDGSAG   ,NDGENG   ,NPROMA   ,NDGSAL   ,NDGENL  ,NGPBLKS
USE YOMGC    , ONLY : YRGSGEOM ,YROROG
USE YOMCT0   , ONLY : NPROC    ,LELAM
USE YOMGEM   , ONLY : NGPTOT   ,NLOENG   ,NGPTOT_CAP
USE YOMMP    , ONLY : NFRSTLOFF ,MYFRSTACTLAT ,MYLSTACTLAT  
USE YOMFPG   , ONLY : LFPOSBUF
USE YOMFPDIM , ONLY : NFPBFIN
USE SURFACE_FIELDS_MIX, ONLY : &
 & YSP_SBD, YSP_SGD, YSP_RRD, YSP_CID, YSD_WSD, YSD_VDD, YSD_VXD,&
 & YSD_VFD, YSD_VVD, YSD_VPD, YSD_VAD, YSD_VCD, YSD_X2D
USE EINT_MOD , ONLY : YRFP

!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=1),INTENT(IN) :: CDCONF
REAL(KIND=JPRB) ,INTENT(INOUT), TARGET :: PSP_SB(NPROMA,YSP_SBD%NLEVS,YSP_SBD%NDIM,NGPBLKS)
REAL(KIND=JPRB) ,INTENT(INOUT), TARGET :: PSP_SG(NPROMA,YSP_SGD%NDIM,NGPBLKS)
REAL(KIND=JPRB) ,INTENT(INOUT), TARGET :: PSP_RR(NPROMA,YSP_RRD%NDIM,NGPBLKS)
REAL(KIND=JPRB) ,INTENT(INOUT), TARGET :: PSP_CI(NPROMA,YSP_CID%NDIM,NGPBLKS)
REAL(KIND=JPRB) ,INTENT(IN)   , TARGET :: PSD_WS(NPROMA,YSD_WSD%NDIM,NGPBLKS)
REAL(KIND=JPRB) ,INTENT(IN)   , TARGET :: PSD_VD(NPROMA,YSD_VDD%NDIM,NGPBLKS)
REAL(KIND=JPRB) ,INTENT(INOUT), TARGET :: PSD_VX(NPROMA,YSD_VXD%NDIM,NGPBLKS)
REAL(KIND=JPRB) ,INTENT(INOUT), TARGET :: PSD_VF(NPROMA,YSD_VFD%NDIM,NGPBLKS)
REAL(KIND=JPRB) ,INTENT(INOUT), TARGET :: PSD_VV(NPROMA,YSD_VVD%NDIM,NGPBLKS)
REAL(KIND=JPRB) ,INTENT(IN)   , TARGET :: PSD_VP(NPROMA,YSD_VPD%NDIM,NGPBLKS)
REAL(KIND=JPRB) ,INTENT(IN)   , TARGET :: PSD_VA(NPROMA,YSD_VAD%NDIM,NGPBLKS)
REAL(KIND=JPRB) ,INTENT(IN)   , TARGET :: PSD_VC(NPROMA,YSD_VCD%NDIM,NGPBLKS)
REAL(KIND=JPRB) ,INTENT(IN)   , TARGET :: PSD_X2(NPROMA,YSD_X2D%NDIM,NGPBLKS)

!     ------------------------------------------------------------------

REAL(KIND=JPRB), ALLOCATABLE :: ZFPBUF1AUX(:,:), ZFPBUF1(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZPARFP1(:)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTEGER(KIND=JPIM) :: IBL, ICEND, IOFF, IOFFBL, IPCT, JKGLO, JROF, IFPCOMP
INTEGER(KIND=JPIM) :: IDUMARR(2)

LOGICAL :: LLINC

!     ------------------------------------------------------------------

INTERFACE
#include "user_clock.h"
END INTERFACE

#include "hpos.intfb.h"
#include "fposhor.intfb.h"
#include "slcomm.intfb.h"
#include "slextpol.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SCAN2M_HPOS',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------
!*       1.    INITIAL SETUP, MAIN LOOP CONTROL.
!     ------------------------------------------------------------------

!*       1.1   INITIAL SETUP

LLINC=.FALSE.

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

CALL GSTATS(8,0)

!*          6.2.1 NON-LAGGED PART OF COMPUTAIONS

IF (.NOT.ALLOCATED(ZFPBUF1)) ALLOCATE(ZFPBUF1(YRFP%NASLB1,NFPBFIN))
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
  CALL HPOS(CDCONF,ICEND,JKGLO,YRGSGEOM(IBL),YROROG(IBL), &
   & PSP_SB(1,1,1,IBL),PSP_SG(1,1,IBL),PSP_RR(1,1,IBL),PSP_CI(1,1,IBL),&
   & PSD_WS(1,1,IBL),PSD_VD(1,1,IBL),PSD_VX(1,1,IBL),PSD_VF(1,1,IBL),PSD_VV(1,1,IBL),&
   & PSD_VP(1,1,IBL),PSD_VA(1,1,IBL),PSD_VC(1,1,IBL),PSD_X2(1,1,IBL),&
   & ZPARFP1,ZFPBUF1AUX)  
  IF (NFPBFIN > 0) THEN
    IF (YRFP%NSLWIDE > 0) THEN
      DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,IFPCOMP)
        ZFPBUF1(YRFP%NSLCORE(JROF),:)=ZFPBUF1AUX(JROF-JKGLO+1,:)
      ENDDO
    ELSE
      IOFFBL=(IBL-1)*NPROMA
      DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,IFPCOMP)
        ZFPBUF1(IOFFBL+JROF-JKGLO+1,:)=ZFPBUF1AUX(JROF-JKGLO+1,:)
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
  ! Buffer "FPBUF1":
  IF (NFPBFIN > 0) THEN
    IF (NPROC > 1) THEN
      CALL SLCOMM(YRFP,IDUMARR,NFPBFIN,LLINC,0,ZFPBUF1)  
    ENDIF
    CALL SLEXTPOL(YRFP,NFPBFIN,IDUMARR,1,ZPARFP1,ZFPBUF1)
  ENDIF
ENDIF

!*          6.2.4 LAGGED PART OF HORIZONTAL POST-PROCESSING

CALL FPOSHOR(ZFPBUF1,CDCONF)

IF (ALLOCATED(ZFPBUF1)) DEALLOCATE(ZFPBUF1)
IF (ALLOCATED(ZPARFP1)) DEALLOCATE(ZPARFP1)
  
CALL GSTATS(8,1)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SCAN2M_HPOS',1,ZHOOK_HANDLE)
END SUBROUTINE SCAN2M_HPOS
