SUBROUTINE EC_PHYS_DRV_AD (KGPCOMP,KSMAX,&
 & PB2,&
 & PGMV,PGMVS,PGFL,PGMVT1,PGMVT1S,PGFLT1,&
 & PSP_SB,PSP_SG,PSP_RR,PSD_VN,PSD_VD,&
 & PGBRAD_OBS_BUF,PGBRAD_RR_BUF_AD,KGBRAD_BUF)

USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK,  ONLY : LHOOK, DR_HOOK
USE YOMDIM,   ONLY : NFLEVG, NPROMA, NGPBLKS
USE YOMSC2,   ONLY : NFLDSLB2
USE YOMGEM,   ONLY : NGPTOT
USE YOMGC,    ONLY : YRGSGEOM, YROROG, TGSGEOM  ,TOROG
USE YOMGMV,   ONLY : NDIMGMV, NDIMGMVS, YT1
USE YOM_YGFL, ONLY : YGFL
USE SURFACE_FIELDS_MIX, ONLY : &
 & YSP_SBD, YSP_SGD, YSP_RRD, YSD_VDD, YSD_VFD, YSD_VND

!**** *EC_PHYS_DRV_AD* - Driver for ECMWF Physics (Adjoint)

!     Purpose.
!     --------
!        OpenMP loop to call EC_PHYS_AD.


!**   Interface.
!     ----------
!        *CALL* *EC_PHYS_DRV_AD(...)*

!        Explicit arguments :
!        --------------------
!        KGPCOMP     : number of elements of arrays for which computations
!                    are performed (used in message passing version)
!        KSMAX     : Horizontal spectral truncation

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Called by GP_MODEL_AD.

!     Reference.
!     ----------

!     Author.
!     -------
!        Tomas Wilhelmsson *ECMWF*

!     Modifications.
!     --------------

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KGPCOMP
INTEGER(KIND=JPIM),INTENT(IN)    :: KSMAX
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB2(NPROMA,NFLDSLB2,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV(NPROMA,NFLEVG,NDIMGMV,NGPBLKS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVS(NPROMA,NDIMGMVS,NGPBLKS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFL(NPROMA,NFLEVG,YGFL%NDIM,NGPBLKS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVT1(NPROMA,NFLEVG,YT1%NDIM,NGPBLKS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVT1S(NPROMA,YT1%NDIMS,NGPBLKS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLT1(NPROMA,NFLEVG,YGFL%NDIM1,NGPBLKS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSP_SB(NPROMA,YSP_SBD%NLEVS,YSP_SBD%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSP_SG(NPROMA,YSP_SGD%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSP_RR(NPROMA,YSP_RRD%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_VN(NPROMA,YSD_VND%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_VD(NPROMA,YSD_VDD%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGBRAD_OBS_BUF(NGPTOT)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGBRAD_RR_BUF_AD(NGPTOT)
INTEGER(KIND=JPIM),INTENT(INOUT) :: KGBRAD_BUF(NGPTOT)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JKGLO, IEND, IBL
 
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "ec_phys_ad.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EC_PHYS_DRV_AD',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

CALL GSTATS(1013,0)
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JKGLO,IEND,IBL)
DO JKGLO=1,NGPTOT,NPROMA
  IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  IBL=(JKGLO-1)/NPROMA+1
  CALL EC_PHYS_AD(IBL,IEND,&
    & JKGLO,IEND,KSMAX,PB2(1,1,IBL),&
    & PGMV(1,1,1,IBL),PGMVS(1,1,IBL),PGFL(1,1,1,IBL),&
    & PGMVT1(1,1,1,IBL),PGMVT1S(1,1,IBL),PGFLT1(1,1,1,IBL),&
    & PSP_SB(1,1,1,IBL),PSP_SG(1,1,IBL),PSP_RR(1,1,IBL),&
    & PSD_VN(1,1,IBL),PSD_VD(1,1,IBL),&
    & YRGSGEOM(IBL),YROROG(IBL),&
    & PGBRAD_OBS_BUF,PGBRAD_RR_BUF_AD,KGBRAD_BUF)  
ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1013,1)

CALL GSTATS_BARRIER(732)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EC_PHYS_DRV_AD',1,ZHOOK_HANDLE)
END SUBROUTINE EC_PHYS_DRV_AD
