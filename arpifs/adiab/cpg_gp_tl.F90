#ifdef RS6K
@PROCESS NOCHECK
#endif
SUBROUTINE CPG_GP_TL(YDGEOMETRY,YDGMV,YDGMV5,&
 !---------------------------------------------------------------------
 ! - INPUT .
 & YDEPHY,YDML_GCONF,YDML_DYN,YDSIMPHL,KST,KEND,LDLFSTEP,PTE,KIBL,&
 & PGFL,&
 !---------------------------------------------------------------------
 ! - INPUT/OUTPUT .
 & PGMV,PGMVS,&
 !---------------------------------------------------------------------
 ! - OUTPUT .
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

!**** *CPG_GP_TL* - Tan. lin. grid point calculations.
!                   initial part of not lagged grid-point calculations.

!     Purpose.
!     --------
!           Tan. lin. grid point calculations.
!           initial part of not lagged grid-point calculations.
!           - get data in buffers.
!           - multiply p-order horizontal derivatives by M**p.
!           - second part of the temporal filter.
!           - calls some GP... routines to initialise some auxiliary variables.
!           - sets-up and PB2.

!           Remark: the way of coding is the most consistent as possible
!           with the way of coding of CPG_GP. Some items present in CPG_GP
!           and not coded in CPG_GP_TL are mentioned by comments.

!**   Interface.
!     ----------
!        *CALL* *CPG_GP_TL(...)*

!        Explicit arguments :
!        --------------------

!     INPUT:
!     ------
!        KST       : first element of work.
!        KEND      : last element of work.
!        LDLFSTEP  : .T.: first time-step (T if NSTEP <= NSTART)
!        PTE       : 1. or 0. according to different configurations.
!        KIBL      : index into YRGSGEOM instance in YDGEOMETRY
!        PGFL      : unified_treatment grid-point fields at t

!     INPUT/OUTPUT:
!     -------------
!        PGMV      : upper air GMV variables at time t and t-dt.
!        PGMVS     : surface GMV variables at time t and t-dt.

!     OUTPUT:
!     -------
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
!        K. Yessad, after CPGTL (old part 4 of CPGTL)
!        Original     : 12 Jul 2004.

! Modifications
! -------------
!   S. Ivatek-S   17-Apr-2007 Over dimensioning of PGPNH and PGPNH5 to
!                NFGPNH+1, boundary checking problem if NFGPNH=0 bf
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!   K. Yessad (Dec 2008): remove dummy CDLOCK + cleanings
!   K. Yessad (Aug 2009): remove LPC_OLD in TL and AD codes.
!   K. Yessad (Nov 2009): cleanings, DT/Dt now pre-computed in CPG_GP_TL.
!   K. Yessad (Jan 2011): introduce INTDYN_MOD structures.
!   K. Yessad (Nov 2011): various contributions.
!   K. Yessad (Nov 2012): simplify testings.
!   T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!   K. Yessad (Dec 2016): Prune obsolete options.
! End Modifications
!     ------------------------------------------------------------------

USE MODEL_DYNAMICS_MOD , ONLY : MODEL_DYNAMICS_TYPE
USE MODEL_GENERAL_CONF_MOD , ONLY : MODEL_GENERAL_CONF_TYPE
USE YOEPHY       , ONLY : TEPHY
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMGMV   , ONLY : TGMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LNHDYN, LTWOTL, LSPRT
USE YOMCST   , ONLY : RD, RV
USE YOMDYNA   ,ONLY : LGRADSP
USE YOMCVER  , ONLY : LVERTFE
USE YOMSIMPHL, ONLY : TSIMPHL
USE INTDYN_MOD,ONLY : YYTTND, YYTCTY5, YYTCTY0, YYTXYBDER0, YYTXYBDER5,&
 & YYTRCP5, YYTRCP95, YYTRCP0, YYTRCP9, YYTXYB5, YYTXYB95, YYTXYB0, YYTXYB9,&
 & YYTGMVT95
!NYC-NH ,YYTHW0   ,YYTHW9   ,YYTHW5

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)            ,INTENT(IN)    :: YDGEOMETRY
TYPE(TGMV)                ,INTENT(INOUT) :: YDGMV
TYPE(TGMV)                ,INTENT(INOUT) :: YDGMV5
TYPE(TEPHY)               ,INTENT(INOUT) :: YDEPHY
TYPE(MODEL_DYNAMICS_TYPE) ,INTENT(INOUT) :: YDML_DYN
TYPE(MODEL_GENERAL_CONF_TYPE),INTENT(INOUT):: YDML_GCONF
TYPE(TSIMPHL)             ,INTENT(INOUT) :: YDSIMPHL
INTEGER(KIND=JPIM)        ,INTENT(IN)    :: KST 
INTEGER(KIND=JPIM)        ,INTENT(IN)    :: KEND 
LOGICAL                   ,INTENT(IN)    :: LDLFSTEP 
REAL(KIND=JPRB)           ,INTENT(IN)    :: PTE 
INTEGER(KIND=JPIM)        ,INTENT(IN)    :: KIBL
REAL(KIND=JPRB)           ,INTENT(INOUT) :: PGFL(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDML_GCONF%YGFL%NDIM) 
REAL(KIND=JPRB)           ,INTENT(INOUT) :: PGMV(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDGMV%NDIMGMV) 
REAL(KIND=JPRB)           ,INTENT(INOUT) :: PGMVS(YDGEOMETRY%YRDIM%NPROMA,YDGMV%NDIMGMVS) 
REAL(KIND=JPRB)           ,INTENT(OUT)   :: PRE0(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)           ,INTENT(OUT)   :: PRE0L(YDGEOMETRY%YRDIM%NPROMA) 
REAL(KIND=JPRB)           ,INTENT(OUT)   :: PRE0M(YDGEOMETRY%YRDIM%NPROMA) 
REAL(KIND=JPRB)           ,INTENT(OUT)   :: PRE0F(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)           ,INTENT(OUT)   :: PXYB0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTXYB0%NDIM) 
!NYC-NH REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUVH0(NPROMNH,0:NFLEVG,YYTHW0%NDIM)
REAL(KIND=JPRB)           ,INTENT(OUT)   :: PHI0(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)           ,INTENT(OUT)   :: PHIF0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)           ,INTENT(OUT)   :: PRCP0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTRCP0%NDIM)
REAL(KIND=JPRB)           ,INTENT(OUT)   :: PCTY0(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG,YYTCTY0%NDIM)
REAL(KIND=JPRB)           ,INTENT(INOUT) :: PKENE0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)           ,INTENT(OUT)   :: PRT0L(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)           ,INTENT(OUT)   :: PRT0M(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)           ,INTENT(OUT)   :: PRE9(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)           ,INTENT(OUT)   :: PRE9F(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)           ,INTENT(OUT)   :: PXYB9(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTXYB9%NDIM) 
REAL(KIND=JPRB)           ,INTENT(OUT)   :: PHI9(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)           ,INTENT(OUT)   :: PHIF9(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)           ,INTENT(OUT)   :: PRCP9(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTRCP9%NDIM)
REAL(KIND=JPRB)           ,INTENT(OUT)   :: PGPPC(YDGEOMETRY%YRDIM%NPROMA,YDML_DYN%YRPTRGPPC%NFGPPC+1)
REAL(KIND=JPRB)           ,INTENT(OUT)   :: PB2(YDGEOMETRY%YRDIM%NPROMA,YDML_DYN%YRPTRSLB2%NFLDSLB2) 
REAL(KIND=JPRB)           ,INTENT(OUT)   :: PGMVT1(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDGMV%YT1%NDIM) 
REAL(KIND=JPRB)           ,INTENT(OUT)   :: PGMVT1S(YDGEOMETRY%YRDIM%NPROMA,YDGMV%YT1%NDIMS) 
REAL(KIND=JPRB)           ,INTENT(OUT)   :: PGFLT1(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDML_GCONF%YGFL%NDIM1) 
REAL(KIND=JPRB)           ,INTENT(OUT)   :: PATND(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTTND%NDIM)
REAL(KIND=JPRB)           ,INTENT(IN)    :: PGFL5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDML_GCONF%YGFL%NDIM5)
REAL(KIND=JPRB)           ,INTENT(IN)    :: PGMV5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDGMV5%YT5%NDIM)
REAL(KIND=JPRB)           ,INTENT(IN)    :: PGMV5S(YDGEOMETRY%YRDIM%NPROMA,YDGMV5%YT5%NDIMS)
REAL(KIND=JPRB)           ,INTENT(IN)    :: PRE5(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)           ,INTENT(IN)    :: PRE5L(YDGEOMETRY%YRDIM%NPROMA) 
REAL(KIND=JPRB)           ,INTENT(IN)    :: PRE5M(YDGEOMETRY%YRDIM%NPROMA) 
REAL(KIND=JPRB)           ,INTENT(IN)    :: PRE5F(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)           ,INTENT(IN)    :: PXYB5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTXYB5%NDIM) 
REAL(KIND=JPRB)           ,INTENT(IN)    :: PRCP5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTRCP5%NDIM)
!NYC-NH REAL(KIND=JPRB)   ,INTENT(IN)    :: PRRED5(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)           ,INTENT(IN)    :: PCTY5(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG,YYTCTY5%NDIM)
REAL(KIND=JPRB)           ,INTENT(IN)    :: PRT5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)           ,INTENT(IN)    :: PRT5L(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)           ,INTENT(IN)    :: PRT5M(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
!NYC-NH REAL(KIND=JPRB)   ,INTENT(IN)    :: PUVH5(NPROMNH,0:NFLEVG,YYTHW5%NDIM)
REAL(KIND=JPRB)           ,INTENT(IN)    :: PRPREF5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
!NYC-NH REAL(KIND=JPRB)   ,INTENT(IN)    :: PGPPC5(NPROMA,NFGPPC+1) 
!NYC-NH REAL(KIND=JPRB)   ,INTENT(IN)    :: PQCHA5L(NPROMNH,NFLEVG)
!NYC-NH REAL(KIND=JPRB)   ,INTENT(IN)    :: PQCHA5M(NPROMNH,NFLEVG)
REAL(KIND=JPRB)           ,INTENT(IN)    :: PXYBDER5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTXYBDER5%NDIM)
REAL(KIND=JPRB)           ,INTENT(IN)    :: PRNHPPI5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)           ,INTENT(IN)    :: PHI5FL(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)           ,INTENT(IN)    :: PHI5FM(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
!NYC-NH REAL(KIND=JPRB)   ,INTENT(IN)    :: PNH15L(NPROMA,NFLEVG)
!NYC-NH REAL(KIND=JPRB)   ,INTENT(IN)    :: PNH15M(NPROMA,NFLEVG)
REAL(KIND=JPRB)           ,INTENT(IN)    :: PGMVT95(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTGMVT95%NDIM)
REAL(KIND=JPRB)           ,INTENT(IN)    :: PRE95(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)           ,INTENT(IN)    :: PXYB95(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTXYB95%NDIM) 
REAL(KIND=JPRB)           ,INTENT(IN)    :: PRCP95(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTRCP95%NDIM)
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

#include "gpctytl.intfb.h"
#include "gpgeotl.intfb.h"
#include "gpgrgeotl.intfb.h"
#include "gpgrptl.intfb.h"
#include "gpgrxybtl.intfb.h"
!NYC-NH #include "gphluvtl.intfb.h"
!NYC-NH #include "gphlwitl.intfb.h"
#include "gpinislb.intfb.h"
#include "gpmpfc.intfb.h"
#include "gphpretl.intfb.h"
#include "gprcptl.intfb.h"
#include "gprttl.intfb.h"
#include "gp_spvtl.intfb.h"
#include "gptf2.intfb.h"
!NYC-NH #include "gpuvs.intfb.h"
#include "gp_tndlagadiab_uv_tl.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPG_GP_TL',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, &
 & YDVAB=>YDGEOMETRY%YRVAB, YDVETA=>YDGEOMETRY%YRVETA, YDVFE=>YDGEOMETRY%YRVFE, YDSTA=>YDGEOMETRY%YRSTA, &
 & YDSTADLR=>YDGEOMETRY%YRSTADLR, YDLAP=>YDGEOMETRY%YRLAP, YDCSGLEG=>YDGEOMETRY%YRCSGLEG, &
 & YDVSPLIP=>YDGEOMETRY%YRVSPLIP,  &
 & YDVSLETA=>YDGEOMETRY%YRVSLETA, YDHSLMER=>YDGEOMETRY%YRHSLMER, YDGSGEOM=>YDGEOMETRY%YRGSGEOM(KIBL),  &
 & YDSPGEOM=>YDGEOMETRY%YSPGEOM, YDDYN=>YDML_DYN%YRDYN,YDPTRSLB2=>YDML_DYN%YRPTRSLB2, &
 & YGFL=>YDML_GCONF%YGFL,  &
 & YDPTRGPPC=>YDML_DYN%YRPTRGPPC)

ASSOCIATE(NDIM=>YGFL%NDIM, NDIM1=>YGFL%NDIM1, NDIM5=>YGFL%NDIM5, YQ=>YGFL%YQ, &
 & NPROMA=>YDDIM%NPROMA, NPROMNH=>YDDIM%NPROMNH, &
 & NFLEVG=>YDDIMV%NFLEVG, LSIMPH=>YDSIMPHL%LSIMPH, &
 & NCURRENT_ITER=>YDDYN%NCURRENT_ITER, &
 & RSTRET=>YDGEM%RSTRET, &
 & NDIMGMV=>YDGMV%NDIMGMV, NDIMGMVS=>YDGMV%NDIMGMVS, YT0=>YDGMV%YT0, &
 & YT1=>YDGMV%YT1, YT9=>YDGMV%YT9, &
 & YT5=>YDGMV5%YT5, &
 & NFGPPC=>YDPTRGPPC%NFGPPC, &
 & MSLB2VVEL=>YDPTRSLB2%MSLB2VVEL, NFLDSLB2=>YDPTRSLB2%NFLDSLB2)
!     ------------------------------------------------------------------

!*       0.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

ZEPS=100.0_JPRB*TINY(1.0_JPRB)
LLSTR=(ABS(RSTRET-1.0_JPRB)>ZEPS)
LLVERCOR=.FALSE.
!NYC-VC IPROMVC=1

!     ------------------------------------------------------------------

!*       1.    INTERFACE TO GLOBAL ARRAYS/WORK FILES.
!              --------------------------------------

PGPPC(:,:)=0.0_JPRB

!*       1.1  TENDENCY COUPLING FOR SURFACE PRESSURE.

! Not coded in the TL code (CALL GPTENCTL).

!*       1.4  PART 2 OF TIME FILTER.

IF(NCURRENT_ITER == 0) THEN
  CALL GPTF2(YDGEOMETRY,YDGMV,&
   ! --- INPUT ---------------------------------------------------------
   & YDML_GCONF,YDDYN,KST,KEND,LDLFSTEP,&
   ! --- INPUT for P.T0.; INPUT/OUTPUT for P.T9. -----------------------
   & PGMV,PGMVS,PGFL)
ENDIF

!*       1.5  MAP FACTOR AND SURFACE PRESSURE VARIABLES.

! * Geographical derivatives of orography (or semi-reduced ones if
!   deep layer equations): calculation has already
!   been done in CPG5_GP, so no need to do it here (contrary to
!   what is done in CPG_GP).

IF(LLSTR) THEN
  IFLAG=0
  CALL GPMPFC(YDGMV,YDML_GCONF,YDDYN,NPROMA,NFLEVG,KST,KEND,IFLAG,YDGSGEOM%GM,PGMV,PGMVS,PGFL)
ENDIF

CALL GP_SPVTL(YDGEOMETRY,YDDYN,YDSIMPHL,KST,KEND,&
 & PGMVS(1,YT0%MSP),PGMVS(1,YT0%MSPL),PGMVS(1,YT0%MSPM),PGMVS(1,YT9%MSP),&
 & PRE0,PRE0L,PRE0M,PRE9,&
 & PGMV5S(1,YT5%MSPL),PGMV5S(1,YT5%MSPM),PRE5,PRE95)

!*       1.6  GET SURFACE VARIABLES.

! Not coded in the TL code 

!*       1.7  SEMI-LAGRANGIAN MASS FIX.

! Not coded in the TL code.

!*       1.8  OZONE PHYSICO-CHEMICAL PROPERTIES AND SUBGRID SURFACE TEMPERATURE

! Not coded in the TL code (CALL GPINOZSTDMTL).

!*       1.9  NUDGING.

! Not coded in the TL code (CALL UPDSSTTL).

!     ------------------------------------------------------------------

!*       3.    INITIALISE AUXILIARY VARIABLES.
!              -------------------------------

!*       3.1   TIME t0 CALCULATIONS.

!*       3.1.1 COMPUTE PRE0, PXYB0, PRE0F.

CALL GPHPRETL(NPROMA,NFLEVG,KST,KEND,YDVAB,PRE0,PRE5,PXYB=PXYB0,PXYB5=PXYB5,PRESF=PRE0F)

!*       3.1.2 COMPUTE ZRPRE0F AND ZXYBDER0.

! * Case of finite elements:
IF(LVERTFE) THEN
  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      ZRPRE0F(JROF,JLEV)=-PRE0F(JROF,JLEV)*PRPREF5(JROF,JLEV)**2
    ENDDO
  ENDDO
ENDIF

CALL GPGRXYBTL(NPROMA,KST,KEND,NFLEVG,YDVAB,PRE0L,PRE0M,PXYB0,ZXYBDER0,&
 & PRE5L,PRE5M,PXYB5,PXYBDER5)

!*       3.1.3 COMPUTE "R", "Cp" AND "Kap=R/Cp".

CALL GPRCPTL(NPROMA,KST,KEND,NFLEVG,&
 & PQ=PGFL(1,1,YQ%MP),PCP=PRCP0(1,1,YYTRCP0%M_CP),PR=PRCP0(1,1,YYTRCP0%M_R),PKAP=PRCP0(1,1,YYTRCP0%M_KAP),&
 & PCP5=PRCP5(1,1,YYTRCP5%M_CP),PR5=PRCP5(1,1,YYTRCP5%M_R))

!*       3.1.4 COMPUTES "RT" AND ITS GRADIENT.

CALL GPRTTL(YDDYN,LSPRT,NPROMA,KST,KEND,NFLEVG,RD,RV,&
 & PRCP5(1,1,YYTRCP5%M_R),PGMV5(1,1,YT5%MT),PGMV5(1,1,YT5%MTL),PGMV5(1,1,YT5%MTM),&
 & PGFL5(1,1,YQ%MP5L),PGFL5(1,1,YQ%MP5M),&
 & PRCP0(1,1,YYTRCP0%M_R),PGMV(1,1,YT0%MT),PGMV(1,1,YT0%MTL),PGMV(1,1,YT0%MTM),&
 & PGFL(1,1,YQ%MPL),PGFL(1,1,YQ%MPM),ZRT0,PRT0L,PRT0M)

!*       3.1.5 COMPUTE QUANTITIES NECESSARY FOR DEEP LAYER EQUATIONS.

! Not coded in the TL code.

!*       3.1.6 COMPUTE QUANTITIES FOR NH MODEL.

IF (LNHDYN) THEN
  ! TL of NH not yet coded.
  ! To be restored and completed when coding the TL of NH.
  !NYC-NH CALL GNHPRETL(...)
  !NYC-NH Calculation of ZRRED0 and ZRTR0.
  !NYC-NH CALL GNHPREHTL(...)
  !NYC-NH CALL GNHGRPRETL(...)
ELSE
  !NYC-NH ZRNHPPI0(1:NPROMNH,1:NFLEVG)=0.0_JPRB
  !NYC-NH Z_PQCHA0L(1:NPROMNH,1:NFLEVG)=0.0_JPRB
  !NYC-NH Z_PQCHA0M(1:NPROMNH,1:NFLEVG)=0.0_JPRB
ENDIF

!*       3.1.7 COMPUTATION OF SOME VERTICAL VELOCITIES.
!*             Solve continuity equation
!              Computation of the vertical velocities
!              "etapt (d prehyd / d eta)" and "omega/prehyd".

CALL GPCTYTL(YDVFE,NPROMA,KST,KEND,NFLEVG,YDVAB,YDVETA,&
 & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MDIV),&
 & PXYB0,PRE0L,PRE0M,ZRPRE0F,PCTY0,&
 & PGMV5(1,1,YT5%MU),PGMV5(1,1,YT5%MV),PGMV5(1,1,YT5%MDIV),&
 & PXYB5,PRE5L,PRE5M,PCTY5(1,0,YYTCTY5%M_PSDIV),PRPREF5)

!*       3.1.8 COMPUTES THE GEOPOTENTIAL HEIGHT "gz" AND ITS GRADIENT.

! * "gz" at full levels and half levels.

PHI0(KST:KEND,NFLEVG)=0.0_JPRB
IF(LNHDYN) THEN
  ! TL of NH not yet coded.
  ! To be restored when coding the TL of NH.
  !NYC-NH CALL GPGEOTL(NPROMA,KST,KEND,NFLEVG,&
  !NYC-NH  & PHI0,PHIF0,PGMV(1,1,YT0%MT),ZRRED0,PXYB0(1,1,YYTXYB0%M_LNPR),PXYB0(1,1,YYTXYB0%M_ALPH),&
  !NYC-NH  & PGMV5(1,1,YT5%MT),PRRED5,PXYB5(1,1,YYTXYB5%M_LNPR),PXYB5(1,1,YYTXYB5%M_ALPH))  
ELSE
  CALL GPGEOTL(NPROMA,KST,KEND,NFLEVG,&
   & PHI0,PHIF0,PGMV(1,1,YT0%MT),PRCP0(1,1,YYTRCP0%M_R),PXYB0(1,1,YYTXYB0%M_LNPR),PXYB0(1,1,YYTXYB0%M_ALPH),&
   & PGMV5(1,1,YT5%MT),PRCP5(1,1,YYTRCP5%M_R),PXYB5(1,1,YYTXYB5%M_LNPR),PXYB5(1,1,YYTXYB5%M_ALPH),&
   & YDGEOMETRY%YRVERT_GEOM)  
ENDIF

! * "grad gz" at full levels and half levels

CALL GPGRGEOTL(YDGEOMETRY,LNHDYN,&
 & NPROMA,KST,KEND,NFLEVG,&
 !NYC-NH & ZRNHPPI0,&
 & PGMV(1,1,YT0%MT),PRCP0(1,1,YYTRCP0%M_R),PRT0L,PRT0M,&
 & PXYB0(1,1,YYTXYB0%M_LNPR),PXYB0(1,1,YYTXYB0%M_ALPH),ZXYBDER0,&
 !NYC-NH & Z_PQCHA0L,Z_PQCHA0M,&
 & Z_PHI0FL,Z_PHI0FM,ZGPHL,ZGPHM,&
 & PRNHPPI5,PGMV5(1,1,YT5%MT),PRCP5(1,1,YYTRCP5%M_R),PRT5L,PRT5M,&
 & PXYB5(1,1,YYTXYB5%M_LNPR&
 !NYC-NH & PQCHA5L,PQCHA5M,PNH15L,PNH15M &
 & ),PXYB5(1,1,YYTXYB5%M_ALPH),PXYBDER5 )

!*       3.1.9 COMPUTES KINETIC ENERGY.

DO JLEV=1,NFLEVG
  DO JROF=KST,KEND
    PKENE0(JROF,JLEV)=(PGMV(JROF,JLEV,YT0%MU)*PGMV5(JROF,JLEV,YT5%MU)&
     & +PGMV(JROF,JLEV,YT0%MV)*PGMV5(JROF,JLEV,YT5%MV))  
  ENDDO
ENDDO

!*       3.1.10 COMPUTES HALF-LEVEL WINDS FOR NH MODEL.

! ky: currently put under LNHDYN contrary to the direct code,
!     because we don't need it for the hydrostatic TL code.
!     This piece of code has not been yet validated
!     (TL of NH not yet available).
IF (LNHDYN.AND.(.NOT.LVERTFE)) THEN

  !NYC-NH ! * this part is not yet coded for lvertfe=true.
  !NYC-NH !   Currently we need it:
  !NYC-NH !   - in the hydrostatic model if LARPHY=T (TL not yet coded)
  !NYC-NH !   - in the NH model (TL not yet coded).
  !NYC-NH !   for lvertfe=true the half level winds must not be computed,
  !NYC-NH !    only the surface winds must be computed.

  !NYC-NH CALL GPHLWITL(NPROMA,KST,KEND,PXYB5(1,1,YYTXYB5%M_LNPR),PXYB5(1,1,YYTXYB5%M_ALPH),&
  !NYC-NH  & PXYB0(1,1,YYTXYB0%M_LNPR),PXYB0(1,1,YYTXYB0%M_ALPH),PUVH0(1,1,YYTHW0%M_WWI))  

  !NYC-NH CALL GPHLUVTL(NPROMA,KST,KEND,&
  !NYC-NH  & PGMV5(1,1,YT5%MU),PGMV5(1,1,YT5%MV),PUVH5(1,1,YYTHW5%M_WWI),&
  !NYC-NH  & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PUVH0)

  !NYC-NH LLDER=LNHDYN
  !NYC-NH CALL GPUVS(NFLEVG,NPROMA,KST,KEND,LLDER, &
  !NYC-NH  & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),ZUS0,ZVS0, &
  !NYC-NH  & PDIVF=PGMV(1,1,YT0%MDIV),PVORF=PGMV(1,1,YT0%MVOR), &
  !NYC-NH  & PUFL=PGMV(1,1,YT0%MUL),PVFL=PGMV(1,1,YT0%MVL), &
  !NYC-NH  & PUS_L=ZUS0_L,PVS_L=ZVS0_L,PUS_M=ZUS0_M,PVS_M=ZVS0_M)

ENDIF

!*       3.1.12 COMPUTES THE PRESSURE FORCE FOR THE RHS OF MOMENTUM EQN.

CALL GPGRPTL(&
 ! --- INPUT ----------------------------------------------------------------
 & LLVERCOR,NPROMA,&
 !NYC-VC & IPROMVC, &
 & NPROMNH,KST,KEND,NFLEVG,&
 & ZRT0,PRT0L,PRT0M,PRE0L,PRE0M,PXYB0,ZXYBDER0,&
 !NYC-NH & ZDELNHPRE0,ZLNNHPREF0L,ZLNNHPREF0M, &
 !NYC-NH & ZRNHPPI0,Z_PQCHA0L,Z_PQCHA0M, &
 & ZGPHL,ZGPHM,Z_PHI0FL,Z_PHI0FM,&
 !NYC-VC & Z_PVCTS0F,Z_PVCMUS0F,ZVCMUS0FL,ZVCMUS0FM,&
 ! --- OUTPUT ---------------------------------------------------------------
 & ZPSGRTL,ZPSGRTM,&
 !NYC-NH & ZSGRTSL,ZSGRTSM, &
 ! --- INPUT-TRAJECTORY -----------------------------------------------------
 & PRT5,PRT5L,PRT5M,PRE5L,PRE5M,PXYB5,PXYBDER5,&
 !NYC-NH & PDELNHPRE5,PLNNHPREF5L,PLNNHPREF5M,PRNHPPI5,PQCHA5L,PQCHA5M, &
 & PHI5FL,PHI5FM&
 & )

! store for next time-step
IF( LGRADSP ) THEN

  ! adjust field with filter result
  ZSGRTL(KST:KEND,1:NFLEVG)=ZPSGRTL(KST:KEND,1:NFLEVG) - (&
   & PGMV(KST:KEND,1:NFLEVG,YT9%MSGRTL) - PGMV(KST:KEND,1:NFLEVG,YT0%MSGRTL))
  ZSGRTM(KST:KEND,1:NFLEVG)=ZPSGRTM(KST:KEND,1:NFLEVG) - (&
   & PGMV(KST:KEND,1:NFLEVG,YT9%MSGRTM) - PGMV(KST:KEND,1:NFLEVG,YT0%MSGRTM))

  ! store for next time-step unfiltered fields
  PGMV(KST:KEND,1:NFLEVG,YT0%MSGRTL)=ZPSGRTL(KST:KEND,1:NFLEVG)
  PGMV(KST:KEND,1:NFLEVG,YT0%MSGRTM)=ZPSGRTM(KST:KEND,1:NFLEVG)

  ! set new values for current timestep
  ZPSGRTL(KST:KEND,1:NFLEVG)=ZSGRTL(KST:KEND,1:NFLEVG)
  ZPSGRTM(KST:KEND,1:NFLEVG)=ZSGRTM(KST:KEND,1:NFLEVG)

ENDIF

!*     3.1.20a COMPUTES [D V/Dt].

! Pressure gradient term + explicit Coriolis + Rayleigh friction
CALL GP_TNDLAGADIAB_UV_TL(YDGEOMETRY,YDGMV,YDEPHY,YDDYN,KST,KEND,YDGSGEOM%RCORI,YDGSGEOM%GNORDL,YDGSGEOM%GNORDM,&
 & ZPSGRTL,ZPSGRTM,PGMV,&
 & PATND(1,1,YYTTND%M_TNDU),PATND(1,1,YYTTND%M_TNDV),&
 & PATND(1,1,YYTTND%M_TNDU_NOC),PATND(1,1,YYTTND%M_TNDV_NOC))

!*     3.1.24 COMPUTES [DT/Dt].

DO JLEV=1,NFLEVG
  !NYC-NH IF (LNHDYN) THEN
  !NYC-NH   DO JROF=KST,KEND
  !NYC-NH     ZRCV5=1.0_JPRB/(1.0_JPRB-PRCP5(JROF,JLEV,YYTRCP5%M_KAP)) -1.0_JPRB
  !NYC-NH     ZRCV=1.0_JPRB/(1.0_JPRB-PRCP5(JROF,JLEV,YYTRCP5%M_KAP))**2 *PRCP0(JROF,JLEV,YYTRCP0%M_KAP)
  !NYC-NH     PATND(JROF,JLEV,YYTTND%M_TNDT)=-ZRCV*PGMV5(JROF,JLEV,YT5%MT)*P3DIVG5(JROF,JLEV) &
  !NYC-NH      & -ZRCV5*PGMV(JROF,JLEV,YT0%MT)*P3DIVG5(JROF,JLEV) &
  !NYC-NH      & -ZRCV5*PGMV5(JROF,JLEV,YT5%MT)*P3DIVG(JROF,JLEV)
  !NYC-NH   ENDDO
  !NYC-NH ELSE 
    DO JROF=KST,KEND
      PATND(JROF,JLEV,YYTTND%M_TNDT)=&
       & PRCP0(JROF,JLEV,YYTRCP0%M_KAP)*PGMV5(JROF,JLEV,YT5%MT)*PCTY5(JROF,JLEV,YYTCTY5%M_VVEL)&
       & +PRCP5(JROF,JLEV,YYTRCP5%M_KAP)*PGMV(JROF,JLEV,YT0%MT)*PCTY5(JROF,JLEV,YYTCTY5%M_VVEL)&
       & +PRCP5(JROF,JLEV,YYTRCP5%M_KAP)*PGMV5(JROF,JLEV,YT5%MT)*PCTY0(JROF,JLEV,YYTCTY0%M_VVEL)
    ENDDO
  !NYC-NH ENDIF
ENDDO

!*       3.2   TIME t9 CALCULATIONS.

IF(.NOT.LTWOTL .AND. NCURRENT_ITER == 0) THEN

!*       3.2.1 COMPUTE PRE9, PXYB9, PRE9F.

  IF (LSIMPH.OR.LNHDYN) THEN
    CALL GPHPRETL(NPROMA,NFLEVG,KST,KEND,YDVAB,PRE9,PRE95,PXYB=PXYB9,PXYB5=PXYB95,PRESF=PRE9F)
  ENDIF

  ! * Case of finite elements: not done in the TL code (ZRPRE9F is useless).

!*       3.2.3 COMPUTE "R", "Cp" AND "Kap=R/Cp".

  IF(LSIMPH) THEN
    CALL GPRCPTL(NPROMA,KST,KEND,NFLEVG,PQ=PGFL(1,1,YQ%MP9),PCP=PRCP9(1,1,YYTRCP9%M_CP),PR=PRCP9(1,1,YYTRCP9%M_R))
  ENDIF

!*       3.2.5 COMPUTE QUANTITIES NECESSARY FOR DEEP LAYER EQUATIONS.

  ! Not coded in the TL code.

!*       3.2.6 COMPUTE QUANTITIES FOR NH MODEL.

  IF(LSIMPH.AND.LNHDYN) THEN
    ! TL of NH not yet coded.
    ! To be restored and completed when coding the TL of NH.
    !NYC-NH CALL GNHPRETL(...)
    !NYC-NH Calculation of ZRRED9.
    !NYC-NH CALL GNHPREHTL(...)
  ENDIF

!*       3.2.8 COMPUTES THE GEOPOTENTIAL HEIGHT "gz" AND ITS GRADIENT.

  ! * "gz" at full levels and half levels.

  IF(LNHDYN.AND.LSIMPH) THEN
    ! TL of NH not yet coded.
    ! To be restored when coding the TL of NH.
    !NYC-NH PHI9(KST:KEND,NFLEVG)=0.0_JPRB
    !NYC-NH CALL GPGEOTL(NPROMA,KST,KEND,NFLEVG,PHI9,PHIF9,&
    !NYC-NH  & PGMV(1,1,YT9%MT),ZRRED9,PXYB9(1,1,YYTXYB9%M_LNPR),PXYB9(1,1,YYTXYB9%M_ALPH),&
    !NYC-NH  & PGMVT95(1,1,YYTGMVT95%M_T),PRRED95,PXYB95(1,1,YYTXYB95%M_LNPR),PXYB95(1,1,YYTXYB95%M_ALPH))  
  ELSEIF ((.NOT.LNHDYN).AND.LSIMPH) THEN
    PHI9(KST:KEND,NFLEVG)=0.0_JPRB
    CALL GPGEOTL(NPROMA,KST,KEND,NFLEVG,PHI9,PHIF9,&
     & PGMV(1,1,YT9%MT),PRCP9(1,1,YYTRCP9%M_R),PXYB9(1,1,YYTXYB9%M_LNPR),PXYB9(1,1,YYTXYB9%M_ALPH),&
     & PGMVT95(1,1,YYTGMVT95%M_T),PRCP95(1,1,YYTRCP95%M_R),PXYB95(1,1,YYTXYB95%M_LNPR),PXYB95(1,1,YYTXYB95%M_ALPH),&
     & YDGEOMETRY%YRVERT_GEOM)  
  ENDIF

!*       3.2.10 COMPUTES HALF-LEVEL WINDS FOR NH MODEL.

  IF(LNHDYN) THEN

    !NYC-NH ! * same remark as for time t half-level winds (not yet properly coded
    !NYC-NH !   for lvertfe=true.

    ! TL of NH not yet coded.
    ! To be restored when coding the TL of NH.

    !NYC-NH ZUVH9(KST:KEND,1:NFLEVG,YYTHW9%M_WWI)=PUVH0(KST:KEND,1:NFLEVG,YYTHW0%M_WWI)
    !NYC-NH CALL GPHLUVTL(NPROMA,KST,KEND,PGMVT95(1,1,YYTGMVT95%M_U),PGMVT95(1,1,YYTGMVT95%M_V),PUVH5(1,1,YYTHW5%M_WWI),&
    !NYC-NH  & PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),ZUVH9)

    !NYC-NH LLDER=.FALSE.
    !NYC-NH CALL GPUVS(NFLEVG,NPROMA,KST,KEND,LLDER, &
    !NYC-NH  & PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),ZUS9,ZVS9)

  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       5.    TIME DIMENSION.
!              ---------------

CALL GPINISLB(&
 ! --- INPUT ---------------------------------------------------------
 & YDGEOMETRY,YGFL,YDDYN,YDPTRSLB2,KST,KEND,PTE,.TRUE.,&
 & PGFL,&
 & PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),PGMV(1,1,YT9%MT),&
 & PGMV(1,1,YT9%MSPD),PGMV(1,1,YT9%MSVD),ZDUM,&
 & PGMVS(1,YT9%MSP),&
 & ZDUM,ZDUM,&
 ! --- OUTPUT --------------------------------------------------------
 & PGMVT1(1,1,YT1%MU),PGMVT1(1,1,YT1%MV),PGMVT1(1,1,YT1%MT),PGFLT1,&
 & PGMVT1(1,1,YT1%MSPD),PGMVT1(1,1,YT1%MSVD),ZDUM,&
 & PGMVT1S(1,YT1%MSP),&
 & PB2,ZDUM,ZDUM,ZDUM,ZDUM)

! * Compute perturbation of vertical velocity:
!   (not coded in GPINISLB because non linear, allows to avoid to code
!   GPINISLBTL).
DO JLEV=1,NFLEVG
  ILVVEL=MSLB2VVEL+JLEV-1
  DO JROF=KST,KEND
    PB2(JROF,ILVVEL)=PCTY5(JROF,JLEV,YYTCTY5%M_VVEL)*PRE0F(JROF,JLEV)&
     & +PRE5F(JROF,JLEV)*PCTY0(JROF,JLEV,YYTCTY0%M_VVEL)
  ENDDO
ENDDO

! Deep layer equations: not coded in the TL code.

! * Update of PGP1 for predictor: not coded in the TL code.

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CPG_GP_TL',1,ZHOOK_HANDLE)
END SUBROUTINE CPG_GP_TL
