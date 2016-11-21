#ifdef RS6K
@PROCESS NOCHECK
#endif
SUBROUTINE CPG_GP_AD(YDGEOMETRY,YDGMV,YDGMV5,&
 !---------------------------------------------------------------------
 ! - INPUT .
 & KST,KEND,LDLRSTEP,PTE,KIBL,&
 !---------------------------------------------------------------------
 ! - INPUT IN TL.
 & PGFL,&
 !---------------------------------------------------------------------
 ! - INPUT/OUTPUT IN TL.
 & PGMV,PGMVS,&
 !---------------------------------------------------------------------
 ! - OUTPUT IN TL.
 & PRE0,PRE0L,PRE0M,PRE0F,PXYB0,&
 !NYC-NH & PUVH0, &
 & PHI0,PHIF0,PRCP0,PCTY0,PKENE0,PRT0L,PRT0M,&
 & PRE9,PRE9F,PXYB9,PHI9,PHIF9,PRCP9,&
 & PGPPC,PB2,PGMVT1,PGMVT1S,PGFLT1,PATND,&
 !---------------------------------------------------------------------
 ! - TRAJECTORY (INPUT) .
 & PGFL5,PGMV5,PGMV5S,&
 & PRE5,PRE5L,PRE5M,PRE5F,PXYB5,PRCP5,&
 !NYC-NH & PRRED5, &
 & PCTY5,PRT5,PRT5L,PRT5M,&
 !NYC-NH & PUVH5, &
 & PRPREF5,&
 !NYC-NH & PGPPC5,&
 !NYC-NH & PQCHA5L,PQCHA5M, &
 & PXYBDER5,PRNHPPI5,PHI5FL,PHI5FM,&
 !NYC-NH & PNH15L,PNH15M, &
 & PGMVT95,PRE95,PXYB95,PRCP95&
 !NYC-NH & PRRED95 &
 & )

!**** *CPG_GP_AD* - Adjoint of grid point calculations.
!                   initial part of not lagged grid-point calculations.

!     Purpose.
!     --------
!           Adjoint of grid point calculations.
!           initial part of not lagged grid-point calculations.
!           - get data in buffers.
!           - multiply p-order horizontal derivatives by M**p.
!           - second part of the temporal filter.
!           - calls some GP... routines to initialise some auxiliary variables.
!           - sets-up and PB2.

!           Remark: the way of coding is the most consistent as possible
!           with the way of coding of CPG_GP. Some items present in CPG_GP
!           and not coded in CPG_GP_AD are mentioned by comments.

!**   Interface.
!     ----------
!        *CALL* *CPG_GP_AD(...)*

!        Explicit arguments :
!        --------------------

!     INPUT:
!     ------
!        KST       : first element of work.
!        KEND      : last element of work.
!        LDLRSTEP  : .T.: first time-step (T if NSTEP < or = 0).
!        PTE       : 1. or 0. according to different configurations.
!        KIBL      : index into YRGSGEOM instance in YDGEOMETRY

!     INPUT IN TL:
!     ------------
!        PGFL      : unified_treatment grid-point fields at t

!     INPUT/OUTPUT IN TL:
!     -------------------
!        PGMV      : upper air GMV variables at time t and t-dt.
!        PGMVS     : surface GMV variables at time t and t-dt.

!     OUTPUT IN TL:
!     -------------
!        PRE0      : hydrostatic pressure "prehyd" at half levels at time t.
!        PRE0L     : zonal component of "grad prehyds" at t.
!        PRE0M     : meridian component of "grad prehyds" at t.
!        PRE0F     : hydrostatic pressure "prehyd" at full levels at time t.
!        PXYB0     : contains pressure depth, "delta", "alpha" at t.
!        PUVH0     : horizontal wind at time t at half levels.
!        PHI0      : geopotential height "gz" at t at half levels.
!        PHIF0     : geopotential height "gz" at t at full levels.
!        PRCP0     : contains "cp", "R" and "Kap=R/Cp" at t.
!        PCTY0     : contains vertical velocities, vertical integral of divergence at t.
!        PKENE0    : kinetic energy at t.
!        PRT0L     : zonal component of "grad RT" at full levels.
!        PRT0M     : meridian component of "grad RT" at full levels.
!        PRE9      : hydrostatic pressure "prehyd" at half levels at t-dt.
!        PRE9F     : hydrostatic pressure "prehyd" at full levels at time t-dt.
!        PXYB9     : contains pressure depth, "delta", "alpha" at t-dt.
!        PHI9      : geopotential height "gz" at t-dt at half levels.
!        PHIF9     : geopotential height "gz" at t-dt at full levels.
!        PRCP9     : contains "cp", "R" and "Kap=R/Cp" at t-dt.
!        PGPPC     : buffer containing some fields used in the PC schemes.
!        PB2       : "SLB2" buffer.
!        PGMVT1    : upper air GMV variables at t+dt.
!        PGMVT1S   : surface GMV variables at t+dt.
!        PGFLT1    : GFL variables at t+dt.
!        PATND     : adiabatic Lagrangian tendencies.

!     TRAJECTORY (INPUT):
!     -------------------
!        PGFL5     : unified_treatment grid-point fields at t.
!        PGMV5     : upper air GMV variables at time t and t-dt.
!        PGMV5S    : surface GMV variables at time t and t-dt.
!        PRE5      : hydrostatic pressure "prehyd" at half levels at time t.
!        PRE5L     : zonal component of "grad prehyds" at t.
!        PRE5M     : meridian component of "grad prehyds" at t.
!        PRE5F     : hydrostatic pressure "prehyd" at full levels at time t.
!        PXYB5     : contains pressure depth, "delta", "alpha" at t.
!        PRCP5     : contains "cp", "R" and "Kap=R/Cp" at t.
!        PRRED5    : reduced gas constant by (1.+Prond) in NH at t. (NYC-NH)
!        PCTY5     : contains vertical velocities, vertical integral of divergence at t.
!        PRT5      : RT at full levels at t.
!        PRT5L     : zonal component of "grad RT" at full levels at t.
!        PRT5M     : meridian component of "grad RT" at full levels at t.
!        PUVH5     : horizontal wind and weights at time t at half levels. (NYC-NH)
!        PRPREF5   : 1/PRE5F.
!        PGPPC5    : buffer containing some fields used only in the PC schemes. (NYC-NH)
!        PQCHA5L   : zonal comp grad(log(pre/prehyd)). (NYC-NH)
!        PQCHA5M   : merid comp grad(log(pre/prehyd)). (NYC-NH)
!        PXYBDER5  : cf. PXYBDER in GPGRXYB (time t).
!        PRNHPPI5  : "prehyd/pre" at full levels (time t).
!        PHI5FL    : zonal comp grad(gz) at full levels
!        PHI5FM    : merid comp grad(gz) at full levels
!        PNH15L    : zonal comp of RT grad(log(prehyd/pre)) at full layers (NYC-NH)
!        PNH15M    : merid comp of RT grad(log(prehyd/pre)) at full layers (NYC-NH)
!        PGMVT95   : GMV at time t-dt at full levels.
!        PRE95     : hydrostatic pressure "prehyd" at half levels at t-dt.
!        PXYB95    : contains pressure depth, "delta", "alpha" at t-dt.
!        PRCP95    : contains "cp", "R" and "Kap=R/Cp" at t-dt.
!        PRRED95   : reduced gas constant by (1.+Prond) in NH at t-dt. (NYC-NH)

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
!        K. Yessad, after CPGAD (old part 4 of CPGAD)

! Modifications
! -------------
!   Original     : 12 Jul 2004.
!   02-Dec-2004 : Y. Seity, add 3 dummy arguments to call GPRCPAD
!   M.Hamrud      15-Jan-2006  Revised GPRCP
!   K.Yessad         Mar-2006 Update according to CPG_GP (new GPGRPAD).
!   S. Ivatek-S   17-Apr-2007 Over dimensioning of PGPNH and PGPNH5 to
!                NFGPNH+1, boundary checking problem if NFGPNH=0 bf
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!   K. Yessad (Dec 2008): remove dummy CDLOCK + cleanings
!   K. Yessad (Aug 2009): remove LPC_OLD in TL and AD codes.
!   K. Yessad (Nov 2009): cleanings, DT/Dt now pre-computed in CPG_GP_AD.
!   K. Yessad (Jan 2011): introduce INTDYN_MOD structures.
!   K. Yessad (Nov 2011): various contributions.
!   K. Yessad (Nov 2012): simplify testings.
!   T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
! End Modifications
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMGMV       , ONLY : TGMV
USE PARKIND1     , ONLY : JPIM, JPRB
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK
USE PTRGPPC      , ONLY : YRPTRGPPC
USE YOMCT0       , ONLY : LNHDYN, LTWOTL, LSPRT
USE YOMCST       , ONLY : RD, RV
USE YOMDYN       , ONLY : YRDYN
USE YOMDYNA      , ONLY : LGRADSP
USE YOMCVER      , ONLY : LVERTFE
USE YOMSIMPHL    , ONLY : YRSIMPHL
USE YOM_YGFL     , ONLY : YGFL
USE PTRSLB2      , ONLY : YRPTRSLB2
USE INTDYN_MOD   , ONLY : YYTTND, YYTCTY5, YYTCTY0, YYTXYBDER0, YYTXYBDER5,&
 & YYTRCP5, YYTRCP95, YYTRCP0, YYTRCP9, YYTXYB5, YYTXYB95, YYTXYB0, YYTXYB9,&
 & YYTGMVT95
!NYC-NH ,YYTHW0, YYTHW9, YYTHW5

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
TYPE(TGMV)        ,INTENT(INOUT) :: YDGMV
TYPE(TGMV)        ,INTENT(INOUT) :: YDGMV5
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
LOGICAL           ,INTENT(IN)    :: LDLRSTEP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTE 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIBL
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFL(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YGFL%NDIM) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDGMV%NDIMGMV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVS(YDGEOMETRY%YRDIM%NPROMA,YDGMV%NDIMGMVS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRE0(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRE0L(YDGEOMETRY%YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRE0M(YDGEOMETRY%YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRE0F(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PXYB0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTXYB0%NDIM) 
!NYC-NH REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUVH0(NPROMNH,0:NFLEVG,YYTHW0%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PHI0(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PHIF0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRCP0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTRCP0%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCTY0(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG,YYTCTY0%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PKENE0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRT0L(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRT0M(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRE9(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRE9F(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PXYB9(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTXYB9%NDIM) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PHI9(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PHIF9(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRCP9(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTRCP9%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGPPC(YDGEOMETRY%YRDIM%NPROMA,YRPTRGPPC%NFGPPC+1)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB2(YDGEOMETRY%YRDIM%NPROMA,YRPTRSLB2%NFLDSLB2) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVT1(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDGMV%YT1%NDIM) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVT1S(YDGEOMETRY%YRDIM%NPROMA,YDGMV%YT1%NDIMS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLT1(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YGFL%NDIM1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PATND(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTTND%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFL5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YGFL%NDIM5)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGMV5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDGMV5%YT5%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGMV5S(YDGEOMETRY%YRDIM%NPROMA,YDGMV5%YT5%NDIMS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRE5(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRE5L(YDGEOMETRY%YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRE5M(YDGEOMETRY%YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRE5F(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXYB5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTXYB5%NDIM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCP5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTRCP5%NDIM)
!NYC-NH REAL(KIND=JPRB)   ,INTENT(IN)    :: PRRED5(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCTY5(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG,YYTCTY5%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRT5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRT5L(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRT5M(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
!NYC-NH REAL(KIND=JPRB)   ,INTENT(IN)    :: PUVH5(NPROMNH,0:NFLEVG,YYTHW5%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRPREF5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
!NYC-NH REAL(KIND=JPRB)   ,INTENT(IN)    :: PGPPC5(NPROMA,NFGPPC+1) 
!NYC-NH REAL(KIND=JPRB)   ,INTENT(IN)    :: PQCHA5L(NPROMNH,NFLEVG)
!NYC-NH REAL(KIND=JPRB)   ,INTENT(IN)    :: PQCHA5M(NPROMNH,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXYBDER5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTXYBDER5%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRNHPPI5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PHI5FL(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PHI5FM(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
!NYC-NH REAL(KIND=JPRB)   ,INTENT(IN)    :: PNH15L(NPROMA,NFLEVG)
!NYC-NH REAL(KIND=JPRB)   ,INTENT(IN)    :: PNH15M(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGMVT95(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTGMVT95%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRE95(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXYB95(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTXYB95%NDIM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCP95(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTRCP95%NDIM)
!NYC-NH REAL(KIND=JPRB)   ,INTENT(IN)    :: PRRED95(NPROMNH,NFLEVG) 
!     ------------------------------------------------------------------
!NYC-NH REAL(KIND=JPRB) :: ZRRED0(NPROMNH,NFLEVG)
REAL(KIND=JPRB) :: ZGPHL(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZGPHM(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG)

REAL(KIND=JPRB) :: ZRT0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZRPRE0F(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
!NYC-NH REAL(KIND=JPRB) :: ZRRED9(NPROMNH,NFLEVG)
REAL(KIND=JPRB) :: ZDUM(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
!NYC-NH REAL(KIND=JPRB) :: ZUVH9(NPROMNH,0:NFLEVG,YYTHW9%NDIM)

!NYC-NH REAL(KIND=JPRB) :: ZRNHPPI0(NPROMNH,NFLEVG)
REAL(KIND=JPRB) :: ZXYBDER0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTXYBDER0%NDIM)
REAL(KIND=JPRB) :: ZPSGRTL(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG),&
 & ZSGRTL(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZPSGRTM(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG),&
 & ZSGRTM(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)

!NYC-NH REAL(KIND=JPRB) :: ZSGRTSL(NPROMNH)
!NYC-NH REAL(KIND=JPRB) :: ZSGRTSM(NPROMNH)
!NYC-NH REAL(KIND=JPRB) :: ZUS0(NPROMA)
!NYC-NH REAL(KIND=JPRB) :: ZVS0(NPROMA)
!NYC-NH REAL(KIND=JPRB) :: ZUS0_L(NPROMNH)
!NYC-NH REAL(KIND=JPRB) :: ZVS0_L(NPROMNH)
!NYC-NH REAL(KIND=JPRB) :: ZUS0_M(NPROMNH)
!NYC-NH REAL(KIND=JPRB) :: ZVS0_M(NPROMNH)
!NYC-NH REAL(KIND=JPRB) :: ZUS9(NPROMA)
!NYC-NH REAL(KIND=JPRB) :: ZVS9(NPROMA)

!NYC-NH REAL(KIND=JPRB) :: Z_PQCHA0L(NPROMNH,NFLEVG)
!NYC-NH REAL(KIND=JPRB) :: Z_PQCHA0M(NPROMNH,NFLEVG)
REAL(KIND=JPRB) :: Z_PHI0FL(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: Z_PHI0FM(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
!NYC-NH REAL(KIND=JPRB) :: ZRCV,ZRCV5

INTEGER(KIND=JPIM) :: JLEV, JROF, ILVVEL, IFLAG
!NYC-VC INTEGER(KIND=JPIM) :: IPROMVC

LOGICAL :: LLSTR
LOGICAL :: LLVERCOR
REAL(KIND=JPRB) :: ZEPS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "gpctyad.intfb.h"
#include "gpgeoad.intfb.h"
#include "gpgrgeoad.intfb.h"
#include "gpgrpad.intfb.h"
#include "gpgrxybad.intfb.h"
!NYC-NH #include "gphluvad.intfb.h"
!NYC-NH #include "gphlwiad.intfb.h"
#include "gpinislbad.intfb.h"
#include "gpmpfc.intfb.h"
#include "gphpread.intfb.h"
#include "gprcpad.intfb.h"
#include "gprtad.intfb.h"
#include "gp_spvad.intfb.h"
#include "gptf2ad.intfb.h"
!NYC-NH #include "gpuvsad.intfb.h"
#include "gp_tndlagadiab_uv_ad.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPG_GP_AD',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP,  &
 & YDVAB=>YDGEOMETRY%YRVAB, YDVETA=>YDGEOMETRY%YRVETA, YDVFE=>YDGEOMETRY%YRVFE, YDSTA=>YDGEOMETRY%YRSTA,  &
 & YDSTADLR=>YDGEOMETRY%YRSTADLR, YDLAP=>YDGEOMETRY%YRLAP, YDCSGLEG=>YDGEOMETRY%YRCSGLEG,  &
 & YDVSPLIP=>YDGEOMETRY%YRVSPLIP, YDVSLETA=>YDGEOMETRY%YRVSLETA, YDHSLMER=>YDGEOMETRY%YRHSLMER, &
 & YDGSGEOM=>YDGEOMETRY%YRGSGEOM(KIBL),  YDSPGEOM=>YDGEOMETRY%YSPGEOM)
ASSOCIATE(NDIM=>YGFL%NDIM, NDIM1=>YGFL%NDIM1, NDIM5=>YGFL%NDIM5, YQ=>YGFL%YQ, &
 & NPROMA=>YDDIM%NPROMA, NPROMNH=>YDDIM%NPROMNH, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & NCURRENT_ITER=>YRDYN%NCURRENT_ITER, &
 & RSTRET=>YDGEM%RSTRET, &
 & NDIMGMV=>YDGMV%NDIMGMV, NDIMGMVS=>YDGMV%NDIMGMVS, YT0=>YDGMV%YT0, &
 & YT1=>YDGMV%YT1, YT9=>YDGMV%YT9, &
 & YT5=>YDGMV5%YT5, &
 & NFGPPC=>YRPTRGPPC%NFGPPC, &
 & MSLB2VVEL=>YRPTRSLB2%MSLB2VVEL, NFLDSLB2=>YRPTRSLB2%NFLDSLB2, &
 & LSIMPH=>YRSIMPHL%LSIMPH)

!     ------------------------------------------------------------------

!*       0.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

ZEPS=100.0_JPRB*TINY(1.0_JPRB)
LLSTR=(ABS(RSTRET-1.0_JPRB)>ZEPS)
LLVERCOR=.FALSE.
!NYC-VC IPROMVC=1

! * Set to zero some local arrays.
ZGPHL(KST:KEND,0:NFLEVG)=0.0_JPRB
ZGPHM(KST:KEND,0:NFLEVG)=0.0_JPRB
ZRT0(KST:KEND,1:NFLEVG)=0.0_JPRB
ZRPRE0F(KST:KEND,1:NFLEVG)=0.0_JPRB
ZXYBDER0(KST:KEND,1:NFLEVG,1:YYTXYBDER0%NDIM)=0.0_JPRB
Z_PHI0FL(KST:KEND,1:NFLEVG)=0.0_JPRB
Z_PHI0FM(KST:KEND,1:NFLEVG)=0.0_JPRB
IF (LNHDYN) THEN
  ! AD of NH not yet coded.
  ! To be restored when coding the AD of NH.
  !NYC-NH PUVH0(KST:KEND,1:NFLEVG,YYTHW0%M_WWI)=0.0_JPRB
  !NYC-NH ZRRED0(KST:KEND,1:NFLEVG)=0.0_JPRB
  !NYC-NH ZRRED9(KST:KEND,1:NFLEVG)=0.0_JPRB
  !NYC-NH ZUVH9(KST:KEND,0:NFLEVG,1:YYTHW9%NDIM)=0.0_JPRB
  !NYC-NH ZRNHPPI0(KST:KEND,1:NFLEVG)=0.0_JPRB
  !NYC-NH ZSGRTSL(KST:KEND)=0.0_JPRB
  !NYC-NH ZSGRTSM(KST:KEND)=0.0_JPRB
  !NYC-NH ZUS0(KST:KEND)=0.0_JPRB
  !NYC-NH ZVS0(KST:KEND)=0.0_JPRB
  !NYC-NH ZUS0_L(KST:KEND)=0.0_JPRB
  !NYC-NH ZVS0_L(KST:KEND)=0.0_JPRB
  !NYC-NH ZUS0_M(KST:KEND)=0.0_JPRB
  !NYC-NH ZVS0_M(KST:KEND)=0.0_JPRB
  !NYC-NH ZUS9(KST:KEND)=0.0_JPRB
  !NYC-NH ZVS9(KST:KEND)=0.0_JPRB
  !NYC-NH Z_PQCHA0L(KST:KEND,1:NFLEVG)=0.0_JPRB
  !NYC-NH Z_PQCHA0M(KST:KEND,1:NFLEVG)=0.0_JPRB
ENDIF

!     ------------------------------------------------------------------

!*       5.    TIME DIMENSION.
!              ---------------

! * Update of PGP1 for predictor: not coded in the AD code.

! * Retrieve sensitivities from the PB2 buffer:

! Deep layer equations: not coded in the AD code.
  
! * Compute perturbation of vertical velocity (AD of some direct
!   code which is in GPINISLB):
DO JLEV=1,NFLEVG
  ILVVEL=MSLB2VVEL+JLEV-1
  DO JROF=KST,KEND
    PRE0F(JROF,JLEV)=PRE0F(JROF,JLEV)&
     & +PCTY5(JROF,JLEV,YYTCTY5%M_VVEL)*PB2(JROF,ILVVEL)
    PCTY0(JROF,JLEV,YYTCTY0%M_VVEL)=PCTY0(JROF,JLEV,YYTCTY0%M_VVEL)&
     & +PRE5F(JROF,JLEV)*PB2(JROF,ILVVEL)
    PB2(JROF,ILVVEL)=0.0_JPRB
  ENDDO
ENDDO

ZDUM(:,:) = 0.0_JPRB
CALL GPINISLBAD(&
 & YDGEOMETRY,KST,KEND,PTE ,&
 & PGFL,&
 & PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),PGMV(1,1,YT9%MT),&
 & PGMV(1,1,YT9%MSPD),PGMV(1,1,YT9%MSVD),&
 & PGMVS(1,YT9%MSP),&
 & PGMVT1(1,1,YT1%MU),PGMVT1(1,1,YT1%MV),PGMVT1(1,1,YT1%MT),PGFLT1,&
 & PGMVT1(1,1,YT1%MSPD),PGMVT1(1,1,YT1%MSVD),&
 & PGMVT1S(1,YT1%MSP),&
 & ZDUM,ZDUM)  

!     ------------------------------------------------------------------

!*       3.    INITIALISE AUXILIARY VARIABLES.
!              -------------------------------

!*       3.2   TIME t9 CALCULATIONS.

IF(.NOT.LTWOTL .AND. NCURRENT_ITER == 0) THEN

!*       3.2.10 COMPUTES HALF-LEVEL WINDS FOR NH MODEL.

  IF(LNHDYN) THEN

    !NYC-NH ! * same remark as for time t half-level winds (not yet properly coded
    !NYC-NH !   for lvertfe=true.

    ! AD of NH not yet coded.
    ! To be restored when coding the AD of NH.

    !NYC-NH LLDER=.FALSE.
    !NYC-NH CALL GPUVSAD(NFLEVG,NPROMA,KST,KEND,LLDER, &
    !NYC-NH  & PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),ZUS9,ZVS9)

    !NYC-NH CALL GPHLUVAD(NPROMA,KST,KEND,PGMVT95(1,1,YYTGMVT95%M_U),PGMVT95(1,1,YYTGMVT95%M_V),PUVH5(1,1,YYTHW5%M_WWI),&
    !NYC-NH  & PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),ZUVH9)
    !NYC-NH PUVH0(KST:KEND,1:NFLEVG,YYTHW0%M_WWI)=PUVH0(KST:KEND,1:NFLEVG,YYTHW0%M_WWI)+ZUVH9(KST:KEND,1:NFLEVG,YYTHW9%M_WWI)

  ENDIF

!*       3.2.8 COMPUTES THE GEOPOTENTIAL HEIGHT "gz" AND ITS GRADIENT.

  ! * "gz" at full levels and half levels.

  IF(LNHDYN.AND.LSIMPH) THEN
    ! AD of NH not yet coded.
    ! To be restored when coding the AD of NH.
    !NYC-NH CALL GPGEOAD(NPROMA,KST,KEND,NFLEVG,PHI9,PHIF9,&
    !NYC-NH  & PGMV(1,1,YT9%MT),ZRRED9,PXYB9(1,1,YYTXYB9%M_LNPR),PXYB9(1,1,YYTXYB9%M_ALPH),&
    !NYC-NH  & PGMVT95(1,1,YYTGMVT95%M_T),PRRED95,PXYB95(1,1,YYTXYB95%M_LNPR),PXYB95(1,1,YYTXYB95%M_ALPH),YDGEOMETRY%YRVERT_GEOM)  
    !NYC-NH PHI9(KST:KEND,NFLEVG)=0.0_JPRB
  ELSEIF ((.NOT.LNHDYN).AND.LSIMPH) THEN
    CALL GPGEOAD(NPROMA,KST,KEND,NFLEVG,PHI9,PHIF9,&
     & PGMV(1,1,YT9%MT),PRCP9(1,1,YYTRCP9%M_R),PXYB9(1,1,YYTXYB9%M_LNPR),PXYB9(1,1,YYTXYB9%M_ALPH),&
     & PGMVT95(1,1,YYTGMVT95%M_T),PRCP95(1,1,YYTRCP95%M_R),PXYB95(1,1,YYTXYB95%M_LNPR),PXYB95(1,1,YYTXYB95%M_ALPH),&
     & YDGEOMETRY%YRVERT_GEOM)  
    PHI9(KST:KEND,NFLEVG)=0.0_JPRB
  ENDIF

!*       3.2.6 COMPUTE QUANTITIES FOR NH MODEL.

  IF(LSIMPH.AND.LNHDYN) THEN
    ! AD of NH not yet coded.
    ! To be restored and completed when coding the AD of NH.
    !NYC-NH CALL GNHPREHAD(...)
    !NYC-NH Calculation of ZRRED9.
    !NYC-NH CALL GNHPREAD(...)
  ENDIF

!*       3.2.5 COMPUTE QUANTITIES NECESSARY FOR DEEP LAYER EQUATIONS.

  ! Not coded in the AD code.

!*       3.2.3 COMPUTE "R", "Cp" AND "Kap=R/Cp".

  IF(LSIMPH) THEN
    CALL GPRCPAD(NPROMA,KST,KEND,NFLEVG,PQ=PGFL(1,1,YQ%MP9),PCP=PRCP9(1,1,YYTRCP9%M_CP),PR=PRCP9(1,1,YYTRCP9%M_R))
  ENDIF

!*       3.2.1 COMPUTE PRE95, PXYB95, PRE95F.

  ! * Case of finite elements: not done in the AD code (ZRPRE9F is useless).

  IF (LSIMPH.OR.LNHDYN) THEN
    CALL GPHPREAD(NPROMA,NFLEVG,KST,KEND,YDVAB,PRE9,PRE95,PXYB=PXYB9,PXYB5=PXYB95,PRESF=PRE9F)
  ENDIF

ENDIF

!*       3.1   TIME t0 CALCULATIONS.

!*     3.1.24 COMPUTES [DT/Dt].

DO JLEV=1,NFLEVG
  !NYC-NH IF (LNHDYN) THEN
  !NYC-NH   DO JROF=KST,KEND
  !NYC-NH     ZRCV5=1.0_JPRB/(1.0_JPRB-PRCP5(JROF,JLEV,YYTRCP5%M_KAP)) -1.0_JPRB
  !NYC-NH     ZRCV=ZRCV-PGMV5(JROF,JLEV,YT5%MT)*P3DIVG5(JROF,JLEV)*PATND(JROF,JLEV,YYTTND%M_TNDT)
  !NYC-NH     PGMV(JROF,JLEV,YT0%MT)=PGMV(JROF,JLEV,YT0%MT)-ZRCV5*P3DIVG5(JROF,JLEV)*PATND(JROF,JLEV,YYTTND%M_TNDT)
  !NYC-NH     P3DIVG(JROF,JLEV)=P3DIVG(JROF,JLEV)-ZRCV5*PGMV5(JROF,JLEV,YT5%MT)*PATND(JROF,JLEV,YYTTND%M_TNDT)
  !NYC-NH     PATND(JROF,JLEV,YYTTND%M_TNDT)=0._JPRB
  !NYC-NH     PRCP0(JROF,JLEV,YYTRCP0%M_KAP)=PRCP0(JROF,JLEV,YYTRCP0%M_KAP) &
  !NYC-NH      & +1.0_JPRB/(1.0_JPRB-PRCP5(JROF,JLEV,YYTRCP5%M_KAP))**2 *ZRCV
  !NYC-NH     ZRCV=0._JPRB
  !NYC-NH   ENDDO
  !NYC-NH ELSE
    DO JROF=KST,KEND
      PRCP0(JROF,JLEV,YYTRCP0%M_KAP)=PRCP0(JROF,JLEV,YYTRCP0%M_KAP)&
       & +PGMV5(JROF,JLEV,YT5%MT)*PCTY5(JROF,JLEV,YYTCTY5%M_VVEL)*PATND(JROF,JLEV,YYTTND%M_TNDT)
      PGMV(JROF,JLEV,YT0%MT)=PGMV(JROF,JLEV,YT0%MT)&
       & +PRCP5(JROF,JLEV,YYTRCP5%M_KAP)*PCTY5(JROF,JLEV,YYTCTY5%M_VVEL)*PATND(JROF,JLEV,YYTTND%M_TNDT)
      PCTY0(JROF,JLEV,YYTCTY0%M_VVEL)=PCTY0(JROF,JLEV,YYTCTY0%M_VVEL)&
       & +PRCP5(JROF,JLEV,YYTRCP5%M_KAP)*PGMV5(JROF,JLEV,YT5%MT)*PATND(JROF,JLEV,YYTTND%M_TNDT)
      PATND(JROF,JLEV,YYTTND%M_TNDT)=0._JPRB
    ENDDO
  !NYC-NH ENDIF
ENDDO

!*     3.1.20a COMPUTES [D V/Dt].
   
! Pressure gradient term + explicit Coriolis + Rayleigh friction
ZPSGRTL(:,:)=0.0_JPRB
ZPSGRTM(:,:)=0.0_JPRB
CALL GP_TNDLAGADIAB_UV_AD(YDGEOMETRY,YDGMV,KST,KEND,YDGSGEOM%RCORI,YDGSGEOM%GNORDL,YDGSGEOM%GNORDM,&
 & ZPSGRTL,ZPSGRTM,PGMV,&
 & PATND(1,1,YYTTND%M_TNDU),PATND(1,1,YYTTND%M_TNDV),&
 & PATND(1,1,YYTTND%M_TNDU_NOC),PATND(1,1,YYTTND%M_TNDV_NOC))

!*       3.1.12 COMPUTES THE PRESSURE FORCE FOR THE RHS OF MOMENTUM EQN.

IF( LGRADSP ) THEN

  ! set new values for current timestep
  ZSGRTL(KST:KEND,1:NFLEVG)=ZPSGRTL(KST:KEND,1:NFLEVG)
  ZSGRTM(KST:KEND,1:NFLEVG)=ZPSGRTM(KST:KEND,1:NFLEVG)

  ! store for next time-step unfiltered fields
  ZPSGRTL(KST:KEND,1:NFLEVG) = PGMV(KST:KEND,1:NFLEVG,YT0%MSGRTL)
  PGMV(KST:KEND,1:NFLEVG,YT0%MSGRTL)=0.0_JPRB
  ZPSGRTM(KST:KEND,1:NFLEVG) = PGMV(KST:KEND,1:NFLEVG,YT0%MSGRTM)
  PGMV(KST:KEND,1:NFLEVG,YT0%MSGRTM)=0.0_JPRB

  ! adjust field with filter result
  ZPSGRTL(KST:KEND,1:NFLEVG) = ZPSGRTL(KST:KEND,1:NFLEVG) + ZSGRTL(KST:KEND,1:NFLEVG)
  PGMV(KST:KEND,1:NFLEVG,YT9%MSGRTL) = PGMV(KST:KEND,1:NFLEVG,YT9%MSGRTL) - ZSGRTL(KST:KEND,1:NFLEVG)
  PGMV(KST:KEND,1:NFLEVG,YT0%MSGRTL) = PGMV(KST:KEND,1:NFLEVG,YT0%MSGRTL) + ZSGRTL(KST:KEND,1:NFLEVG)

  ZPSGRTM(KST:KEND,1:NFLEVG) = ZPSGRTM(KST:KEND,1:NFLEVG) + ZSGRTM(KST:KEND,1:NFLEVG)
  PGMV(KST:KEND,1:NFLEVG,YT9%MSGRTM) = PGMV(KST:KEND,1:NFLEVG,YT9%MSGRTM) - ZSGRTM(KST:KEND,1:NFLEVG)
  PGMV(KST:KEND,1:NFLEVG,YT0%MSGRTM) = PGMV(KST:KEND,1:NFLEVG,YT0%MSGRTM) + ZSGRTM(KST:KEND,1:NFLEVG)

ENDIF

CALL GPGRPAD(&
 ! --- INPUT ----------------------------------------------------------------
 & LLVERCOR,NPROMA,&
 !NYC-VC & IPROMVC, &
 & NPROMNH,KST,KEND,NFLEVG,&
 ! --- INPUT IN TL ----------------------------------------------------------
 & ZRT0,PRT0L,PRT0M,PRE0L,PRE0M,PXYB0,ZXYBDER0,&
 !NYC-NH & ZDELNHPRE0,ZLNNHPREF0L,ZLNNHPREF0M, &
 !NYC-NH & ZRNHPPI0,Z_PQCHA0L,Z_PQCHA0M, &
 & ZGPHL,ZGPHM,Z_PHI0FL,Z_PHI0FM,&
 !NYC-VC & Z_PVCTS0F,Z_PVCMUS0F,ZVCMUS0FL,ZVCMUS0FM,&
 ! --- OUTPUT IN TL ---------------------------------------------------------
 & ZPSGRTL,ZPSGRTM,&
 !NYC-NH & ZSGRTSL,ZSGRTSM, &
 ! --- INPUT-TRAJECTORY -----------------------------------------------------
 & PRT5,PRT5L,PRT5M,PRE5L,PRE5M,PXYB5,PXYBDER5,&
 !NYC-NH & PDELNHPRE5,PLNNHPREF5L,PLNNHPREF5M,PRNHPPI5,PQCHA5L,PQCHA5M, &
 & PHI5FL,PHI5FM&
 & )

!*       3.1.10 COMPUTES HALF-LEVEL WINDS FOR NH MODEL.

! ky: currently put under LNHDYN contrary to the direct code,
!     because we don't need it for the hydrostatic AD code.
!     This piece of code has not been yet validated
!     (AD of NH not yet available).
IF (LNHDYN.AND.(.NOT.LVERTFE)) THEN

  ! * this part is not yet coded for lvertfe=true.
  !   Currently we need it:
  !   - in the hydrostatic model if LARPHY=T (AD not yet coded)
  !   - in the NH model (AD not yet coded).
  !   for lvertfe=true the half level winds must not be computed,
  !    only the surface winds must be computed.

  ! AD of NH not yet coded.
  ! To be restored when coding the AD of NH.

  !NYC-NH LLDER=LNHDYN
  !NYC-NH CALL GPUVSAD(NFLEVG,NPROMA,KST,KEND,LLDER, &
  !NYC-NH  & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),ZUS0,ZVS0, &
  !NYC-NH  & PDIVF=PGMV(1,1,YT0%MDIV),PVORF=PGMV(1,1,YT0%MVOR), &
  !NYC-NH  & PUFL=PGMV(1,1,YT0%MUL),PVFL=PGMV(1,1,YT0%MVL), &
  !NYC-NH  & PUS_L=ZUS0_L,PVS_L=ZVS0_L,PUS_M=ZUS0_M,PVS_M=ZVS0_M)

  !NYC-NH CALL GPHLUVAD(NPROMA,KST,KEND,&
  !NYC-NH  & PGMV5(1,1,YT5%MU),PGMV5(1,1,YT5%MV),PUVH5(1,1,YYTHW5%M_WWI),&
  !NYC-NH  & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PUVH0)

  !NYC-NH CALL GPHLWIAD(NPROMA,KST,KEND,PXYB5(1,1,YYTXYB5%M_LNPR),PXYB5(1,1,YYTXYB5%M_ALPH),&
  !NYC-NH  & PXYB0(1,1,YYTXYB0%M_LNPR),PXYB0(1,1,YYTXYB0%M_ALPH),PUVH0(1,1,YYTHW0%M_WWI))

ENDIF

!*       3.1.9 COMPUTES KINETIC ENERGY.

DO JLEV=1,NFLEVG
  DO JROF=KST,KEND
    PGMV(JROF,JLEV,YT0%MU)=PGMV(JROF,JLEV,YT0%MU)+&
     & PGMV5(JROF,JLEV,YT5%MU)*PKENE0(JROF,JLEV)
    PGMV(JROF,JLEV,YT0%MV)=PGMV(JROF,JLEV,YT0%MV)+&
     & PGMV5(JROF,JLEV,YT5%MV)*PKENE0(JROF,JLEV)
    PKENE0(JROF,JLEV)=0.0_JPRB
  ENDDO
ENDDO

!*       3.1.8 COMPUTES THE GEOPOTENTIAL HEIGHT "gz" AND ITS GRADIENT.

! * "grad gz" at full levels and half levels
CALL GPGRGEOAD(YDGEOMETRY%YRVERT_GEOM,LNHDYN,&
 & NPROMA,KST,KEND,NFLEVG,&
 !NYC-NH & ZRNHPPI0,&
 & PGMV(1,1,YT0%MT),PRCP0(1,1,YYTRCP0%M_R),PRT0L,PRT0M,&
 & PXYB0(1,1,YYTXYB0%M_LNPR),PXYB0(1,1,YYTXYB0%M_ALPH),ZXYBDER0,&
 !NYC-NH & Z_PQCHA0L,Z_PQCHA0M,&
 & Z_PHI0FL,Z_PHI0FM,ZGPHL,ZGPHM,&
 & PRNHPPI5,PGMV5(1,1,YT5%MT),PRCP5(1,1,YYTRCP5%M_R),PRT5L,PRT5M,&
 & PXYB5(1,1,YYTXYB5%M_LNPR&
 !NYC-NH & PQCHA5L,PQCHA5M,PNH15L,PNH15M  &
 & ),PXYB5(1,1,YYTXYB5%M_ALPH),PXYBDER5 )

! * "gz" at full levels and half levels.
IF(LNHDYN) THEN
  ! AD of NH not yet coded.
  ! To be restored when coding the AD of NH.
  !NYC-NH CALL GPGEOAD(NPROMA,KST,KEND,NFLEVG,&
  !NYC-NH  & PHIF0,PGMV(1,1,YT0%MT),ZRRED0,PXYB0(1,1,YYTXYB0%M_LNPR),PXYB0(1,1,YYTXYB0%M_ALPH),&
  !NYC-NH  & PGMV5(1,1,YT5%MT),PRRED5,PXYB5(1,1,YYTXYB5%M_LNPR),PXYB5(1,1,YYTXYB5%M_ALPH),YDGEOMETRY%YRVERT_GEOM)
ELSE
  CALL GPGEOAD(NPROMA,KST,KEND,NFLEVG,&
   & PHI0,PHIF0,PGMV(1,1,YT0%MT),PRCP0(1,1,YYTRCP0%M_R),PXYB0(1,1,YYTXYB0%M_LNPR),PXYB0(1,1,YYTXYB0%M_ALPH),&
   & PGMV5(1,1,YT5%MT),PRCP5(1,1,YYTRCP5%M_R),PXYB5(1,1,YYTXYB5%M_LNPR),PXYB5(1,1,YYTXYB5%M_ALPH),YDGEOMETRY%YRVERT_GEOM)  
ENDIF
PHI0(KST:KEND,NFLEVG)=0.0_JPRB

!*       3.1.7 COMPUTATION OF SOME VERTICAL VELOCITIES.
!*             Solve continuity equation
!              Computation of the vertical velocities
!              "etapt (d prehyd / d eta)" and "omega/prehyd".

CALL GPCTYAD(NPROMA,KST,KEND,NFLEVG,YDGEOMETRY%YRVERT_GEOM,&
 & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MDIV),&
 & PXYB0,PRE0L,PRE0M,ZRPRE0F,PCTY0,&
 & PGMV5(1,1,YT5%MU),PGMV5(1,1,YT5%MV),PGMV5(1,1,YT5%MDIV),&
 & PXYB5,PRE5L,PRE5M,PCTY5(1,0,YYTCTY5%M_PSDIV),PRPREF5)  

!*       3.1.6 COMPUTE QUANTITIES FOR NH MODEL.

IF (LNHDYN) THEN
  ! AD of NH not yet coded.
  ! To be restored and completed when coding the AD of NH.
  !NYC-NH CALL GNHGRPREAD(...)
  !NYC-NH CALL GNHPREHAD(...)
  !NYC-NH Calculation of ZRRED0 and ZRTR0.
  !NYC-NH CALL GNHPREAD(...)
ELSE
  !NYC-NH ZRNHPPI0(1:NPROMNH,1:NFLEVG)=0.0_JPRB
  !NYC-NH Z_PQCHA0L(1:NPROMNH,1:NFLEVG)=0.0_JPRB
  !NYC-NH Z_PQCHA0M(1:NPROMNH,1:NFLEVG)=0.0_JPRB
ENDIF

!*       3.1.5 COMPUTE QUANTITIES NECESSARY FOR DEEP LAYER EQUATIONS.

! Not coded in the AD code.

!*       3.1.4 COMPUTES "RT" AND ITS GRADIENT.

CALL GPRTAD(LSPRT,NPROMA,KST,KEND,NFLEVG,RD,RV,&
 & PRCP5(1,1,YYTRCP5%M_R),PGMV5(1,1,YT5%MT),PGMV5(1,1,YT5%MTL),PGMV5(1,1,YT5%MTM),&
 & PGFL5(1,1,YQ%MP5L),PGFL5(1,1,YQ%MP5M),&
 & PRCP0(1,1,YYTRCP0%M_R),PGMV(1,1,YT0%MT),PGMV(1,1,YT0%MTL),PGMV(1,1,YT0%MTM),&
 & PGFL(1,1,YQ%MPL),PGFL(1,1,YQ%MPM),ZRT0,PRT0L,PRT0M)

!*       3.1.3 COMPUTE "R", "Cp" AND "Kap=R/Cp".

CALL GPRCPAD(NPROMA,KST,KEND,NFLEVG,&
 & PQ=PGFL(1,1,YQ%MP),PCP=PRCP0(1,1,YYTRCP0%M_CP),PR=PRCP0(1,1,YYTRCP0%M_R),PKAP=PRCP0(1,1,YYTRCP0%M_KAP),&
 & PCP5=PRCP5(1,1,YYTRCP5%M_CP),PR5=PRCP5(1,1,YYTRCP5%M_R))

!*       3.1.2 COMPUTE ZRPRE0F AND ZXYBDER0.

CALL GPGRXYBAD(NPROMA,KST,KEND,NFLEVG,YDVAB,PRE0L,PRE0M,PXYB0,ZXYBDER0,&
 & PRE5L,PRE5M,PXYB5,PXYBDER5)

! * Case of finite elements:
IF(LVERTFE) THEN
  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      PRE0F(JROF,JLEV)=PRE0F(JROF,JLEV)&
       & -ZRPRE0F(JROF,JLEV)*PRPREF5(JROF,JLEV)**2
    ENDDO
  ENDDO
ENDIF

!*       3.1.1 COMPUTE PRE0, PXYB0, PRE0F.

CALL GPHPREAD(NPROMA,NFLEVG,KST,KEND,YDVAB,PRE0,PRE5,PXYB=PXYB0,PXYB5=PXYB5,PRESF=PRE0F)

!     ------------------------------------------------------------------

!*       1.    INTERFACE TO GLOBAL ARRAYS/WORK FILES.
!              --------------------------------------

!*       1.9  NUDGING.

! Not coded in the AD code (CALL UPDSSTAD).

!*       1.8  OZONE PHYSICO-CHEMICAL PROPERTIES AND SUBGRID SURFACE TEMPERATURE

! Not coded in the AD code (CALL GPINOZSTDMAD).

!*       1.7  SEMI-LAGRANGIAN MASS FIX.

! Not coded in the AD code.

!*       1.6  GET SURFACE VARIABLES.

! Not coded in the AD code 

!*       1.5  MAP FACTOR AND SURFACE PRESSURE VARIABLES.

! * Geographical derivatives of orography (or semi-reduced ones if
!   deep layer equations): calculation has already
!   been done in CPG5_GP, so no need to do it here (contrary to
!   what is done in CPG_GP).

CALL GP_SPVAD(YDGEOMETRY,KST,KEND,&
 & PGMVS(1,YT0%MSP),PGMVS(1,YT0%MSPL),PGMVS(1,YT0%MSPM),PGMVS(1,YT9%MSP),&
 & PRE0,PRE0L,PRE0M,PRE9,&
 & PGMV5S(1,YT5%MSPL),PGMV5S(1,YT5%MSPM),PRE5,PRE95)

IF(LLSTR) THEN
  IFLAG=0
  CALL GPMPFC(YDGMV,NPROMA,NFLEVG,KST,KEND,IFLAG,YDGSGEOM%GM,PGMV,PGMVS,PGFL)
ENDIF

!*       1.4  PART 2 OF TIME FILTER.

IF(.NOT.LTWOTL .AND. NCURRENT_ITER == 0) THEN
  CALL GPTF2AD(YDGEOMETRY,YDGMV,&
   ! --- INPUT ---------------------------------------------------------
   & KST,KEND,LDLRSTEP,&
   ! --- INPUT for P.T0.; INPUT/OUTPUT for P.T9. -----------------------
   & PGMV,PGMVS,PGFL)
ENDIF

!*       1.3  SPONGE AT THE TOP OF THE MODEL (ACADEMIC SIMULATIONS).

! Not coded in the AD code (CALL GPSPNGAD).

!*       1.1  TENDENCY COUPLING FOR SURFACE PRESSURE.

! Not coded in the AD code (CALL GPTENCAD).

IF (LNHDYN)  PGPPC(:,:)=0.0_JPRB

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CPG_GP_AD',1,ZHOOK_HANDLE)
END SUBROUTINE CPG_GP_AD
