#ifdef RS6K
@PROCESS NOCHECK
#endif
SUBROUTINE CPG_DRV_TL(&
 !---------------------------------------------------------------------
 ! - INPUT .
 & CDCONF,KGPCOMP,YDGSGEOM,YDCSGEOM,YDOROG,YDSL,&
 !---------------------------------------------------------------------
 ! - INPUT/OUTPUT .
 & PGMV,PGMVS,PGFL,&
 !---------------------------------------------------------------------
 ! - OUTPUT .
 & PB1,PB2,PGMVT1,PGMVT1S,PGFLT1, &
 !---------------------------------------------------------------------
 ! - TRAJECTORY .
 & PB15,PGMV5,PGMV5S,PGFL5,PTRAJEC)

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
!   T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!   F. Vana  28-Nov-2013 : Redesigned trajectory handling.
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LSLAG
USE YOMCT3   , ONLY : NSTEP
USE YOMDYN   , ONLY : YRDYN
USE YOMGEM   , ONLY : YRGEM
USE YOMCSGEOM, ONLY : TCSGEOM
USE YOMGSGEOM, ONLY : TGSGEOM
USE YOMOROG  , ONLY : TOROG
USE YOMSC2   , ONLY : NFLDSLB2, NFLDSLB1, NFLDSLB15
USE YOM_YGFL , ONLY : YGFL
USE YOMGMV   , ONLY : YRGMV
USE YOMGMV5  , ONLY : YRGMV5
USE EINT_MOD , ONLY : SL_STRUCT
USE YOMTRAJ  , ONLY : TRAJ_TYPE

!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF
INTEGER(KIND=JPIM),INTENT(IN)    :: KGPCOMP
TYPE(TGSGEOM)     ,INTENT(IN)    :: YDGSGEOM(YRDIM%NGPBLKS)
TYPE(TCSGEOM)     ,INTENT(IN)    :: YDCSGEOM(YRDIM%NGPBLKS)
TYPE(TOROG)       ,INTENT(IN)    :: YDOROG(YRDIM%NGPBLKS)
TYPE(SL_STRUCT),   INTENT(INOUT) :: YDSL
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV(YRDIM%NPROMA,YRDIMV%NFLEVG,YRGMV%NDIMGMV,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVS(YRDIM%NPROMA,YRGMV%NDIMGMVS,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFL(YRDIM%NPROMA,YRDIMV%NFLEVG,YGFL%NDIM,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PB1(YDSL%NASLB1,NFLDSLB1)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PB2(YRDIM%NPROMA,NFLDSLB2,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGMVT1(YRDIM%NPROMA,YRDIMV%NFLEVG,YRGMV%YT1%NDIM,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGMVT1S(YRDIM%NPROMA,YRGMV%YT1%NDIMS,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGFLT1(YRDIM%NPROMA,YRDIMV%NFLEVG,YGFL%NDIM1,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PB15(YDSL%NASLB1,NFLDSLB15)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV5(YRDIM%NPROMA,YRDIMV%NFLEVG,YRGMV5%YT5%NDIM,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV5S(YRDIM%NPROMA,YRGMV5%YT5%NDIMS,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFL5(YRDIM%NPROMA,YRDIMV%NFLEVG,YGFL%NDIM5,YRDIM%NGPBLKS)
TYPE(TRAJ_TYPE)   ,INTENT(INOUT) :: PTRAJEC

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
ASSOCIATE(NPROMNH=>YRDIM%NPROMNH, NPROMA=>YRDIM%NPROMA, NGPBLKS=>YRDIM%NGPBLKS, &
 & NPROMM=>YRDIM%NPROMM, &
 & YT1=>YRGMV%YT1, YT0=>YRGMV%YT0, YT9=>YRGMV%YT9, &
 & NGPTOT=>YRGEM%NGPTOT, RSTRET=>YRGEM%RSTRET, &
 & NFLEVG=>YRDIMV%NFLEVG, &
 & YT5=>YRGMV5%YT5, &
 & BETADT=>YRDYN%BETADT, TDT=>YRDYN%TDT)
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
   & PGMV(1,1,1,IBL),PGMVS(1,1,IBL),PGFL(1,1,1,IBL), &
   & PB1,PB2(1,1,IBL),PGMVT1(1,1,1,IBL),PGMVT1S(1,1,IBL),PGFLT1(1,1,1,IBL), &
   & PB15,PGMV5(1,1,1,IBL),PGMV5S(1,1,IBL),PGFL5(1,1,1,IBL),&
   & PTRAJEC%PHYS(IBL),PTRAJEC%PHYS_TLAD(IBL),&
   & PTRAJEC%SRFC(IBL),PTRAJEC%CST(IBL),PTRAJEC%SLAG(IBL))

ENDDO
!$OMP END PARALLEL DO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPG_DRV_TL',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE CPG_DRV_TL
