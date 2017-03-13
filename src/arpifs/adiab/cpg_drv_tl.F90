#ifdef RS6K
@PROCESS NOCHECK
#endif
SUBROUTINE CPG_DRV_TL(&
 !---------------------------------------------------------------------
 ! - INPUT .
 & CDCONF,KGPCOMP,YDGSGEOM,YDCSGEOM,YDOROG,YDSL,&
 & PFORCEU,PFORCEV,PFORCET,PFORCEQ,&
 !---------------------------------------------------------------------
 ! - INPUT/OUTPUT .
 & PGMV,PGMVS,PGFL,&
 !---------------------------------------------------------------------
 ! - OUTPUT .
 & PB1,PB2,PGMVT1,PGMVT1S,PGFLT1, &
 !---------------------------------------------------------------------
 ! - TRAJECTORY .
 & PB15,PGMV5,PGMV5S,PGFL5)

!**** *CPG_DRV_TL* - Tan. lin. grid point calculations driver.

!     Purpose.
!     --------
!           Tan. lin. grid point calculations driver routine.

!**   Interface.
!     ----------
!        *CALL* *CPG_DRV_TL(...)*

!        Explicit arguments :
!        --------------------

!      INPUT:
!      ------
!       CDCONF         : configuration of work
!       KGPCOMP        : total number of grid points:
!                        ndglg*ndlon in global / ndguxg*ndlon in LAM
!                        used for model computations.
!       YDGSGEOM       : grid point geometry.
!       YDCSGEOM       : transformed sphere definition.
!       YDOROG         : grid point orography.
!       YDSL           : SL_STRUCT definition

!      INPUT/OUTPUT:
!      -------------
!       PGMV           : upper air GMV variables at t and t-dt.
!       PGMVS          : surface GMV variables at t and t-dt.
!       PGFL           : unified_treatment grid-point fields at t

!      OUTPUT:
!      -------
!       PB1            : "SLBUF1" buffer for interpolations in SL scheme.
!       PB2            : "SLBUF2" buffer.
!       PGMVT1         : upper air GMV variables buffer.
!       PGMVT1S        : surface GMV variables buffer.
!       PGFLT1         : GFL variables buffer.

!      TRAJECTORY:
!      -----------
!       PB15           : "SLBUF15" buffer.
!       PGMV5          : upper air GMV variables at t and t-dt.
!       PGMV5S         : surface GMV variables at t and t-dt.
!       PGFL5          : unified_treatment grid-point fields at t

!        Implicit arguments :
!        --------------------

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
!      Tomas Wilhelmsson  *ECMWF*
!      Original     : 2012-04-02

! Modifications
! -------------
!   K. Yessad (Nov 2012): simplify testings.
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : NPROMA, NPROMM, NPROMNH, NGPBLKS
USE YOMDIMV  , ONLY : NFLEVG
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LSLAG
USE YOMCT3   , ONLY : NSTEP
USE YOMDYN   , ONLY : BETADT   ,TDT
USE YOMGC    , ONLY : TGSGEOM, TOROG
USE YOMGEM   , ONLY : TCSGEOM, NGPTOT, RSTRET
USE YOMSC2   , ONLY : NFLDSLB2, NFLDSLB1, NFLDSLB15
USE YOM_YGFL , ONLY : YGFL, YQ
USE YOMGMV   , ONLY : NDIMGMV, NDIMGMVS, YT0, YT9, YT1
USE YOMGMV5  , ONLY : YT5
USE EINT_MOD , ONLY : SL_STRUCT

!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF
INTEGER(KIND=JPIM),INTENT(IN)    :: KGPCOMP
TYPE(TGSGEOM)     ,INTENT(IN)    :: YDGSGEOM(NGPBLKS)
TYPE(TCSGEOM)     ,INTENT(IN)    :: YDCSGEOM(NGPBLKS)
TYPE(TOROG)       ,INTENT(IN)    :: YDOROG(NGPBLKS)
TYPE(SL_STRUCT),   INTENT(INOUT) :: YDSL
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFORCEU(NPROMA,NFLEVG,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFORCEV(NPROMA,NFLEVG,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFORCET(NPROMA,NFLEVG,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFORCEQ(NPROMA,NFLEVG,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV(NPROMA,NFLEVG,NDIMGMV,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVS(NPROMA,NDIMGMVS,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFL(NPROMA,NFLEVG,YGFL%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PB1(YDSL%NASLB1,NFLDSLB1)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PB2(NPROMA,NFLDSLB2,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGMVT1(NPROMA,NFLEVG,YT1%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGMVT1S(NPROMA,YT1%NDIMS,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGFLT1(NPROMA,NFLEVG,YGFL%NDIM1,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PB15(YDSL%NASLB1,NFLDSLB15)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV5(NPROMA,NFLEVG,YT5%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV5S(NPROMA,YT5%NDIMS,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFL5(NPROMA,NFLEVG,YGFL%NDIM5,NGPBLKS)

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZEPS
REAL(KIND=JPRB) :: ZDT, ZDTPHY, ZTE, ZBETADT

INTEGER(KIND=JPIM) :: JKGLO
INTEGER(KIND=JPIM) :: IBL

LOGICAL :: LLFSTEP
LOGICAL :: LLSTR
LOGICAL :: LLUSEPB1

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "cpgtl.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CPG_DRV_TL',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1.    Local scalar initializations.
!              -----------------------------

IF(NSTEP > 0) THEN
  LLFSTEP=.FALSE.
ELSE
  LLFSTEP=.TRUE.
ENDIF

LLUSEPB1=LSLAG

ZEPS=100.0_JPRB*TINY(1.0_JPRB)
LLSTR=(ABS(RSTRET-1.0_JPRB)>ZEPS)

! * Time dimension.
ZDT=0.0_JPRB
ZDTPHY=0.0_JPRB
ZTE=0.0_JPRB
IF (CDCONF == 'A') THEN
  ZDT=TDT
  ZDTPHY=TDT
  ZTE=1.0_JPRB
  ZBETADT=BETADT
ELSE
  WRITE(NULOUT,*)'*********ERROR ON CDCONF'
  CALL ABOR1('CPG_DRV_TL: ABOR1 CALLED')
ENDIF

!     ------------------------------------------------------------------

!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JKGLO,IBL)

DO JKGLO=1,KGPCOMP,NPROMA

  IBL=(JKGLO-1)/NPROMA+1

  CALL CPGTL(&
   & LLFSTEP,LLUSEPB1,LLSTR, &
   & KGPCOMP,JKGLO,YDGSGEOM(IBL),YDCSGEOM(IBL),YDOROG(IBL), &
   & ZDT,ZDTPHY,ZTE,ZBETADT,YDSL, &
   & PFORCEU(1,1,IBL),PFORCEV(1,1,IBL),&
   & PFORCET(1,1,IBL),PFORCEQ(1,1,IBL),&
   & PGMV(1,1,1,IBL),PGMVS(1,1,IBL),PGFL(1,1,1,IBL), &
   & PB1,PB2(1,1,IBL),PGMVT1(1,1,1,IBL),PGMVT1S(1,1,IBL),PGFLT1(1,1,1,IBL), &
   & PB15,PGMV5(1,1,1,IBL),PGMV5S(1,1,IBL),PGFL5(1,1,1,IBL))

ENDDO

!$OMP END PARALLEL DO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPG_DRV_TL',1,ZHOOK_HANDLE)
END SUBROUTINE CPG_DRV_TL
