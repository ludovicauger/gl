SUBROUTINE CPG5_GP( &
 !---------------------------------------------------------------------
 ! - INPUT .
 & KST,KEND,KSTGLO,LDLADNMI, &
 & PGM,POROG, &
 & POROGL_RE,POROGM_RE,POROGLL_RE,POROGMM_RE,POROGLM_RE, &
 !---------------------------------------------------------------------
 ! - INPUT/OUTPUT .
 & PGFL5,PGMV5,PGMV5S, &
 !---------------------------------------------------------------------
 ! - OUTPUT .
 & POROGL,POROGM, &
 & PGMVT95,PGFLT95, &
 & PRE5,PRE5L,PRE5M,PRE5F,PXYB5,PRPREF5,&
 & PUVH5,PHI5,PHIF5,PRCP5,PRRED5,PCTY5,PRT5,PRT5L,PRT5M, &
 & PRE95,PRE95F,PXYB95,PRRED95,PHI95,PHIF95,PRCP95, &
 & PGPPC5,PQS,PQS1,PTS,PTS1,PSNS,PSD_VF5,PQCHA5L,PQCHA5M, &
 & PXYBDER5,PRNHPPI5,PHI5FL,PHI5FM,PNH15L,PNH15M)

!**** *CPG5_GP* - Grid point calculations:
!                initial part of not lagged grid-point calculations
!                for the trajectory in TL and AD codes.

!     Purpose.
!     --------
!           Grid point calculations:
!           initial part of not lagged grid-point calculations,
!           for the trajectory in TL and AD codes.
!           - get data in buffers.
!           - multiply p-order horizontal derivatives by M**p.
!           - calls some GP... routines to initialise some auxiliary variables.

!           This routine has the same structure as CPG_GP, but it works on
!           trajectory arrays (the name of which ending by 5 or 95)
!           and does some calls to RDPHTR.. routines. Only a subset of CPG_GP
!           is done under CPG5_GP. The call of CPG5_GP is due to the fact that,
!           when computing the trajectory in the direct code, all the variables
!           computed by CPG_GP are not saved on buffers (too expensive in memory):
!           some of them need to be recomputed by CPG5_GP when calling the TL
!           or AD code.

!           Abbreviation "vwv" stands for "vertical wind variable".

!**   Interface.
!     ----------
!        *CALL* *CPG5_GP(...)*

!        Explicit arguments :
!        --------------------

!     INPUT:
!     ------
!        KST       : first element of work.
!        KEND      : last element of work.
!        KSTGLO    : global offset.
!        LDLADNMI  : .T. if adiabatic NNMI iteration.
!        PGM       : mapping factor.
!        POROG     : surface orography.
!        POROGL_RE : zonal component of "vnabla'(surf orography)"
!        POROGM_RE : meridian component of "vnabla'(surf orography)"
!        POROGLL_RE: second order zonal reduced der. of the orography.
!        POROGMM_RE: second order merid reduced der. of the orography.
!        POROGLM_RE: second order crossed reduced der. of the orography.

!     INPUT/OUTPUT:
!     -------------
!        PGFL5     : unified_treatment grid-point fields at t
!        PGMV5     : upper air GMV variables at time t and t-dt.
!        PGMV5S    : surface GMV variables at time t and t-dt.

!     OUTPUT:
!     -------
!        POROGL    : zonal component of "grad(surf orography)"
!        POROGM    : meridian component of "grad(surf orography)"
!        PGMVT95   : GMV at time t-dt at full levels.
!        PGFLT95   : GFL at time t-dt at full levels.
!        PRE5      : hydrostatic pressure "prehyd" at half levels at time t.
!        PRE5L     : zonal component of "grad prehyds" at t.
!        PRE5M     : meridian component of "grad prehyds" at t.
!        PRE5F     : hydrostatic pressure "prehyd" at full levels at time t.
!        PXYB5     : contains pressure depth, "delta", "alpha" at t.
!        PRPREF5   : 1/PRE5F.
!        PUVH5     : horizontal wind at time t at half levels.
!        PHI5      : geopotential height "gz" at t at half levels.
!        PHIF5     : geopotential height "gz" at t at full levels.
!        PRCP5     : contains "cp", "R" and "Kap=R/Cp" at t.
!        PRRED5    : reduced gas constant by (1.+Prond) in NH at t.
!        PCTY5     : contains vertical velocities, vertical integral of divergence at t.
!        PRT5      : RT at full levels at t.
!        PRT5L     : zonal component of "grad RT" at full levels at t.
!        PRT5M     : meridian component of "grad RT" at full levels at t.
!        PRE95     : hydrostatic pressure "prehyd" at half levels at t-dt.
!        PRE95F    : hydrostatic pressure "prehyd" at full levels at time t-dt.
!        PXYB95    : contains pressure depth, "delta", "alpha" at t-dt.
!        PRRED95   : reduced gas constant by (1.+Prond) in NH at t-dt.
!        PHI95     : geopotential height "gz" at t-dt at half levels.
!        PHIF95    : geopotential height "gz" at t-dt at full levels.
!        PRCP95    : contains "cp", "R" and "Kap=R/Cp" at t-dt.
!        PGPPC5    : buffer containing some fields used in the PC schemes.
!        PQS       : surface specific humidity at t or t-dt accord. to ltwotl.
!        PQS1      : surface specific humidity at t+dt.
!        PTS       : surface temperature at t or t-dt accord. to ltwotl.
!        PTS1      : surface temperature at t+dt.
!        PSNS      : mass of snow per unit surf at t or t-dt accord. to ltwotl.
!        PSD_VF5   : surface fields(recovered by GET_TRAJ_SFC).
!        PQCHA5L   : zonal comp grad(log(pre/prehyd)).
!        PQCHA5M   : merid comp grad(log(pre/prehyd)).
!        PXYBDER5  : cf. PXYBDER in GPGRXYB (time t).
!        PRNHPPI5  : "prehyd/pre" at full levels (time t).
!        PHI5FL    : zonal comp grad(gz) at full levels
!        PHI5FM    : merid comp grad(gz) at full levels
!        PNH15L    : zonal comp of RT grad(log(prehyd/pre)) at full layers
!        PNH15M    : merid comp of RT grad(log(prehyd/pre)) at full layers

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ARPEGE documentation vol 2 ch 1 and vol 3 ch 6

!     Author.
!     -------
!        K. YESSAD, after part 3 of CPGTL and CPGAD.

! Modifications
! -------------
!   Original : 08 Jul 2004
!   06-Jan-2005 K. Yessad: old GPGRP renamed into GPGRP_OLD.
!   31-Mar-2005 K. Yessad: new GPGRP.
!   M.Hamrud  15-Jan-2006  Revised GPRCP
!   S. Ivatek-S.  10-Apr-2007  Initialisation NEC
!   S. Ivatek-S.  17-Apr-2007  Over dimensioning of PGPNH5 to NFGPNH+1,
!                          boundary checking problem if NFGPNH=0 bf
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!   K.Yessad (Aug 2009): remove LPC_OLD in TL and AD codes.
!   K. Yessad (Jan 2011): introduce INTDYN_MOD structures + cleanings.
!   O.Riviere (Feb 11): add QL/QI in TL/AD
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   ,NPROMNH  ,NPROMM   ,NFGPPC
USE YOMCT0   , ONLY : LRUBC    ,LNHDYN   ,LTWOTL   ,LSPRT    ,LPC_FULL
USE YOMIOPNH , ONLY : NG3NH95  ,LTRAJNH
USE YOMCT3   , ONLY : NSTEP
USE YOMCST   , ONLY : RD       ,RV
USE YOMDYN   , ONLY : SITLAF   ,NCURRENT_ITER
USE YOMGEM   , ONLY : YRVAB    ,RSTRET
USE YOMCVER  , ONLY : LVERTFE
USE YOMSIMPHL, ONLY : LSIMPH   ,LTRAJPS  ,LPROCLDTL
USE YOMIOP   , ONLY : NG3D95   ,NG2D95   ,NG2DS5
USE YOPHLC   , ONLY : LSPHLC
USE YOM_YGFL , ONLY : YGFL     ,YQ       ,YL       ,YI
USE YOMGMV   , ONLY : YT5
USE SURFACE_FIELDS_MIX, ONLY : YSD_VFD
USE TRAJECTORY_MOD, ONLY: GET_TRAJ_SFC
USE INTDYN_MOD,ONLY : YYTVC    ,YYTHW5   ,YYTCTY5  ,YYTXYBDER5, &
 & YYTRCP5  ,YYTRCP95 ,YYTXYB5  ,YYTXYB95 ,YYTGMVT95,YYTGFLT95

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTGLO 
LOGICAL           ,INTENT(IN)    :: LDLADNMI 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROG(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGL_RE(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGM_RE(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGLL_RE(NPROMNH) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGMM_RE(NPROMNH) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGLM_RE(NPROMNH) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFL5(NPROMA,NFLEVG,YGFL%NDIM5) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV5(NPROMA,NFLEVG,YT5%NDIM) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV5S(NPROMA,YT5%NDIMS) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: POROGL(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: POROGM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGMVT95(NPROMA,NFLEVG,YYTGMVT95%NDIM)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGFLT95(NPROMA,NFLEVG,YYTGFLT95%NDIM)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRE5(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRE5L(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRE5M(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRE5F(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PXYB5(NPROMA,NFLEVG,YYTXYB5%NDIM) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRPREF5(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUVH5(NPROMNH,0:NFLEVG,YYTHW5%NDIM)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PHI5(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PHIF5(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRCP5(NPROMA,NFLEVG,YYTRCP5%NDIM)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRRED5(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCTY5(NPROMA,0:NFLEVG,YYTCTY5%NDIM)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRT5(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRT5L(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRT5M(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRE95(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRE95F(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PXYB95(NPROMA,NFLEVG,YYTXYB95%NDIM) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRRED95(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PHI95(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PHIF95(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRCP95(NPROMA,NFLEVG,YYTRCP95%NDIM)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGPPC5(NPROMA,NFGPPC+1) ! curr. not used; to be used later with PC scheme
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQS(NPROMM) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQS1(NPROMM) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTS(NPROMM) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTS1(NPROMM) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSNS(NPROMM) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSD_VF5(NPROMA,YSD_VFD%NDIM5)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQCHA5L(NPROMNH,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQCHA5M(NPROMNH,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PXYBDER5(NPROMA,NFLEVG,YYTXYBDER5%NDIM)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRNHPPI5(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PHI5FL(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PHI5FM(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PNH15L(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PNH15M(NPROMA,NFLEVG)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IFLAG, INHFIELDS, IPROMVC
INTEGER(KIND=JPIM) :: IFIELDS, I_KSTEP, IBLK
INTEGER(KIND=JPIM) :: JLEV, JROF

LOGICAL :: LLVERCOR
LOGICAL :: LLSTR

REAL(KIND=JPRB) :: ZGPH5L(NPROMA,0:NFLEVG)
REAL(KIND=JPRB) :: ZGPH5M(NPROMA,0:NFLEVG)
REAL(KIND=JPRB) :: ZSNS1(NPROMM)              ! cf. PSNS but at time t+dt.
REAL(KIND=JPRB) :: ZEVT0(NPROMA)
REAL(KIND=JPRB) :: ZPSPT95(NPROMA)
REAL(KIND=JPRB) :: ZNHPPI5(NPROMA,NFLEVG)    ! "pre/prehyd" at full levels (time t).
REAL(KIND=JPRB) :: ZOROGLL(NPROMNH)
REAL(KIND=JPRB) :: ZOROGMM(NPROMNH)
REAL(KIND=JPRB) :: ZOROGLM(NPROMNH)

REAL(KIND=JPRB) :: ZDUM3(NPROMA,NFLEVG,3)
REAL(KIND=JPRB) :: ZDUM(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZDUMSPT(NPROMA)
REAL(KIND=JPRB) :: ZDUM_VCRS(1,0:NFLEVG,YYTVC%NDIM)
REAL(KIND=JPRB) :: ZEPS,ZEPS2
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "gpcty.intfb.h"
#include "gpgeo.intfb.h"
#include "gpgrgeo.intfb.h"
#include "gpgrxyb.intfb.h"
#include "gphluv.intfb.h"
#include "gphlwi.intfb.h"
#include "gpmpfc.intfb.h"
#include "gpmpfc_gmvs.intfb.h"
#include "gppref.intfb.h"
#include "gppreh.intfb.h"
#include "gprcp.intfb.h"
#include "gprt.intfb.h"
#include "gp_spv.intfb.h"
#include "gpxyb.intfb.h"
#include "rdnhtrajm.intfb.h"
#include "rdphtrajm.intfb.h"
#include "rdphtrsf.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPG5_GP',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       0.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

ZEPS=100.0_JPRB*TINY(1.0_JPRB)
ZEPS2=1.E-12_JPRB
LLSTR=(ABS(RSTRET-1.0_JPRB)>ZEPS)
ZDUM3(:,:,:)=0.0_JPRB
ZDUM(:,:)=0.0_JPRB
ZDUMSPT(:)=0.0_JPRB

! --- Relaxation of thin layer hypothesis not yet coded ----------------------
LLVERCOR=.FALSE.
IPROMVC=1

! Protection against negative condensed water species after advection
IF (LPROCLDTL) THEN
  IF (LTWOTL) THEN
    DO JLEV=1,NFLEVG
      DO JROF=KST,KEND
        IF (PGFL5(JROF,JLEV,YL%MP) < ZEPS2) PGFL5(JROF,JLEV,YL%MP)=0.0_JPRB
        IF (PGFL5(JROF,JLEV,YI%MP) < ZEPS2) PGFL5(JROF,JLEV,YI%MP)=0.0_JPRB
      ENDDO
    ENDDO
  ELSE
    DO JLEV=1,NFLEVG
      DO JROF=KST,KEND
        IF (PGFL5(JROF,JLEV,YL%MP9) < ZEPS2) PGFL5(JROF,JLEV,YL%MP9)=0.0_JPRB
        IF (PGFL5(JROF,JLEV,YI%MP9) < ZEPS2) PGFL5(JROF,JLEV,YI%MP9)=0.0_JPRB
      ENDDO
    ENDDO
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       1.    INTERFACE TO GLOBAL ARRAYS/WORKFILES, AND READ TRAJECTORY.
!              ----------------------------------------------------------

!*       1.1    Geographical derivatives of orography
!               -------------------------------------

DO JROF=KST,KEND
  POROGL(JROF)=POROGL_RE(JROF)*PGM(JROF)
  POROGM(JROF)=POROGM_RE(JROF)*PGM(JROF)
ENDDO
IF(LNHDYN) THEN
  ! ky: curr. not used; may be necessary later in NH
  DO JROF=KST,KEND
    ZOROGLL(JROF)=POROGLL_RE(JROF)*PGM(JROF)**2
    ZOROGMM(JROF)=POROGMM_RE(JROF)*PGM(JROF)**2
    ZOROGLM(JROF)=POROGLM_RE(JROF)*PGM(JROF)**2
  ENDDO
ENDIF

!*       1.2    Initialization of NHS traj array (iteration)
!               --------------------------------------------

!*       1.2.1  Read stored model trajectory at t-dt.

! switch off most of T-DT in case where we are in the NHS iteration

IF ((NCURRENT_ITER == 0).OR.(NCURRENT_ITER > 0 .AND. LPC_FULL)) THEN

  ! simplified physics
  IF (LTRAJPS.AND..NOT.LDLADNMI) THEN
    IFIELDS=NG3D95*NFLEVG+NG2D95
    CALL RDPHTRAJM(NSTEP,KST,KEND,KSTGLO,IFIELDS,&
     & PGMVT95(1,1,YYTGMVT95%M_U),PGMVT95(1,1,YYTGMVT95%M_V),PGMVT95(1,1,YYTGMVT95%M_T),&
     & PGFLT95(1,1,YYTGFLT95%M_Q),PGFLT95(1,1,YYTGFLT95%M_L),PGFLT95(1,1,YYTGFLT95%M_I),ZPSPT95)
    CALL RDPHTRSF(NSTEP,KST,KEND,KSTGLO,NG2DS5,PQS,PTS,PSNS)
    I_KSTEP=NSTEP+1
    CALL RDPHTRSF(I_KSTEP,KST,KEND,KSTGLO,NG2DS5,PQS1,PTS1,ZSNS1)
  ENDIF

  ! NHS predictive step
  IF (LNHDYN.AND.LTRAJNH) THEN
    INHFIELDS=NG3NH95*NFLEVG+1
    CALL RDNHTRAJM(NSTEP,KST,KEND,KSTGLO,INHFIELDS,&
     & PGMVT95(1,1,YYTGMVT95%M_SPD),PGMVT95(1,1,YYTGMVT95%M_SVD),PGMVT95(1,1,YYTGMVT95%M_DIV),&
     & PGMVT95(1,1,YYTGMVT95%M_U),PGMVT95(1,1,YYTGMVT95%M_V),PGMVT95(1,1,YYTGMVT95%M_T),ZPSPT95)
  ENDIF

ENDIF

!*       1.3    Get surface variables from incore traj
!               --------------------------------------

IBLK=(KSTGLO-1)/NPROMA+1
IF (((NCURRENT_ITER == 0).OR.(NCURRENT_ITER > 0 .AND. LPC_FULL)) &
 & .AND.(LSIMPH.OR.LSPHLC)) THEN
  CALL GET_TRAJ_SFC(NSTEP,IBLK,KST,KEND,PSD_VF=PSD_VF5)
ENDIF

!*       1.4    Map factor
!               ----------

IF(LLSTR) THEN

  IFLAG=0

  CALL GPMPFC(&
   ! --- INPUT ---------------------------------------------------------
   & KST,KEND,IFLAG,PGM,&
   ! --- INPUT/OUTPUT --------------------------------------------------
   & PGMV5(1,1,YT5%MU),PGMV5(1,1,YT5%MV),PGMV5(1,1,YT5%MDIV),&
   & PGMV5(1,1,YT5%MTL),PGMV5(1,1,YT5%MTM),&
   & PGMV5(1,1,YT5%MSPDL),PGMV5(1,1,YT5%MSPDM),&
   & PGMV5(1,1,YT5%MSVDL),PGMV5(1,1,YT5%MSVDM),&
   & ZDUM,ZDUM,&
   & ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,&
   & PGMV5(1,1,YT5%MUL),PGMV5(1,1,YT5%MVL),PGMV5(1,1,YT5%MVOR),&
   & ZDUM,ZDUM,ZDUM,&
   & PGFL5)

  CALL GPMPFC_GMVS(&
   ! --- INPUT ---------------------------------------------------------
   & KST,KEND,IFLAG,PGM,&
   ! --- INPUT/OUTPUT --------------------------------------------------
   & PGMV5S(1,YT5%MSPL),PGMV5S(1,YT5%MSPM),&
   & ZDUMSPT,ZDUMSPT)

ENDIF

!*       1.5    surface pressure variable and surface variables.
!               ------------------------------------------------

CALL GP_SPV(LDLADNMI,.TRUE.,KST,KEND,&
 & PGMV5S(1,YT5%MSP),PGMV5S(1,YT5%MSPL),PGMV5S(1,YT5%MSPM),&
 & ZPSPT95,ZDUMSPT,ZDUMSPT,&
 & PRE5,PRE5L,PRE5M,PRE95,ZDUMSPT,ZDUMSPT)

!     ------------------------------------------------------------------

!*       3.    INITIALISE AUXILIARY VARIABLES.
!              -------------------------------

!*       3.1   TIME t0 CALCULATIONS.
!              ---------------------

!*       3.1.1  Compute half layer hydrostatic pressure

CALL GPPREH(NPROMA,KST,KEND,NFLEVG,YRVAB%VAH,YRVAB%VBH,PRE5)

!*       3.1.2  Compute auxillary arrays related to the vertical
!               and hydrostatic pressure at full levels

CALL GPXYB(NPROMA,KST,KEND,NFLEVG,YRVAB%VDELB,YRVAB%VC,PRE5,&
 & PXYB5(1,1,YYTXYB5%M_DELP),PXYB5(1,1,YYTXYB5%M_RDELP),PXYB5(1,1,YYTXYB5%M_LNPR),PXYB5(1,1,YYTXYB5%M_ALPH),&
 & PXYB5(1,1,YYTXYB5%M_RTGR),PXYB5(1,1,YYTXYB5%M_RPRE),PXYB5(1,1,YYTXYB5%M_RPP))

CALL GPPREF(NPROMA,KST,KEND,NFLEVG,PXYB5(1,1,YYTXYB5%M_ALPH),PRE5,PRE5F)

IF ((NCURRENT_ITER == 0).OR.(NCURRENT_ITER > 0 .AND. LPC_FULL)) THEN

  IF(LVERTFE) THEN
    DO JLEV=1,NFLEVG
      DO JROF=KST,KEND
        PRPREF5(JROF,JLEV)=1.0_JPRB/PRE5F(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF

  CALL GPGRXYB(NPROMA,KST,KEND,NFLEVG,.TRUE.,YRVAB%VC,YRVAB%VBH,PRE5L,PRE5M,PXYB5,PXYBDER5)

!*       3.1.3  Compute R, Cp and Kap=R/Cp

  CALL GPRCP(NPROMA,KST,KEND,NFLEVG,PQ=PGFL5(1,1,YQ%MP5),&
   & PCP=PRCP5(1,1,YYTRCP5%M_CP),PR=PRCP5(1,1,YYTRCP5%M_R),PKAP=PRCP5(1,1,YYTRCP5%M_KAP))

!*       3.1.4  Computations of RT and its derivatives

  CALL GPRT(LSPRT,NPROMA,KST,KEND,NFLEVG,RD,RV,PRCP5(1,1,YYTRCP5%M_R),&
   & PGMV5(1,1,YT5%MT),PGMV5(1,1,YT5%MTL),&
   & PGMV5(1,1,YT5%MTM),PGFL5(1,1,YQ%MP5L),PGFL5(1,1,YQ%MP5M),&
   & PRT5,PRT5L,PRT5M)

!*       3.1.5  Compute quantities for NH model.

  IF (LNHDYN) THEN
    CALL ABOR1(' CPG5_GP: NH model not yet coded for AD and TL ')
    ! not yet coded (see CPG_GP)
    ! call GNHPRE
    ! calculation of PRRED5,ZRTR5
    ! call GNHPREH
    ! call GNHGRPRE
  ELSE
    ZNHPPI5(1:NPROMA,1:NFLEVG)=1.0_JPRB
    PRNHPPI5(1:NPROMA,1:NFLEVG)=1.0_JPRB
  ENDIF

!*       3.1.6  Solve continuity equation
!               and compute some vertical velocities.

  CALL GPCTY(NPROMA,IPROMVC,KST,KEND,NFLEVG,LLVERCOR,LRUBC,YRVAB%VDELB,YRVAB%VBH,&
   & PGMV5(1,1,YT5%MU),PGMV5(1,1,YT5%MV),PGMV5(1,1,YT5%MDIV),ZEVT0,&
   & PXYB5,PRE5L,PRE5M,ZDUM_VCRS,PRPREF5,PCTY5)

!*       3.1.7  Integrate Hydrostatics
!               Computes the geopotential height "gz" and its gradient.

  ! * "gz" at full levels and half levels.

  PHI5(KST:KEND,NFLEVG)=POROG(KST:KEND)

  IF(LNHDYN) THEN
    CALL GPGEO(NPROMA,KST,KEND,NFLEVG,PHI5,PHIF5,&
     & PGMV5(1,1,YT5%MT),PRRED5,PXYB5(1,1,YYTXYB5%M_LNPR),PXYB5(1,1,YYTXYB5%M_ALPH))
  ELSE
    CALL GPGEO(NPROMA,KST,KEND,NFLEVG,PHI5,PHIF5,&
     & PGMV5(1,1,YT5%MT),PRCP5(1,1,YYTRCP5%M_R),PXYB5(1,1,YYTXYB5%M_LNPR),PXYB5(1,1,YYTXYB5%M_ALPH))
  ENDIF

  ! * "grad gz" at full levels and half levels.
                                                                                
  CALL GPGRGEO(LNHDYN,NPROMA,KST,KEND,NFLEVG,&
   & PRNHPPI5,PGMV5(1,1,YT5%MT),PRCP5(1,1,YYTRCP5%M_R),PRT5L,PRT5M,&
   & PXYB5(1,1,YYTXYB5%M_LNPR),PXYB5(1,1,YYTXYB5%M_ALPH),PXYBDER5,&
   & PQCHA5L,PQCHA5M,&
   & POROGL,POROGM,&
   & PHI5FL,PHI5FM,ZGPH5L,ZGPH5M,&
   & PNH1L=PNH15L,PNH1M=PNH15M)

!*       3.1.8  Compute half-level winds for non-hydrostatic.

  IF(LNHDYN) THEN
    ! ky: if VFE, condition of call to GPHLWI+GPHLUV has to be updated later
    !     when implementing NH+VFE TL and AD codes.
    CALL GPHLWI(NPROMA,KST,KEND,PXYB5(1,1,YYTXYB5%M_LNPR),PXYB5(1,1,YYTXYB5%M_ALPH),PUVH5(1,1,YYTHW5%M_WWI))
    CALL GPHLUV(NPROMA,KST,KEND,PGMV5(1,1,YT5%MU),PGMV5(1,1,YT5%MV),PUVH5)
  ENDIF

ENDIF

!*       3.2   TIME t9 CALCULATIONS.
!              ---------------------

IF (.NOT.LTWOTL) THEN

  IF ((LSIMPH.AND..NOT.LDLADNMI).OR.&
   & (LNHDYN.AND.((NCURRENT_ITER == 0).OR.(NCURRENT_ITER > 0 .AND. LPC_FULL)))&
   & )THEN

!*       3.2.1  Compute half layer hydrostatic pressure

    CALL GPPREH(NPROMA,KST,KEND,NFLEVG,YRVAB%VAH,YRVAB%VBH,PRE95)

!*       3.2.2  Compute auxillary arrays related to the vertical
!               and hydrostatic pressure at full levels.

    CALL GPXYB(NPROMA,KST,KEND,NFLEVG,YRVAB%VDELB,YRVAB%VC,PRE95,&
     & PXYB95(1,1,YYTXYB95%M_DELP),PXYB95(1,1,YYTXYB95%M_RDELP),PXYB95(1,1,YYTXYB95%M_LNPR),PXYB95(1,1,YYTXYB95%M_ALPH),&
     & PXYB95(1,1,YYTXYB95%M_RTGR),PXYB95(1,1,YYTXYB95%M_RPRE),PXYB95(1,1,YYTXYB95%M_RPP))
    CALL GPPREF(NPROMA,KST,KEND,NFLEVG,PXYB95(1,1,YYTXYB95%M_ALPH),PRE95,PRE95F)

  ENDIF

  IF ((NCURRENT_ITER == 0).OR.(NCURRENT_ITER > 0 .AND. LPC_FULL)) THEN

!*       3.2.3  Compute R, Cp and Kap=Cp/R

    IF (LSIMPH.AND..NOT.LDLADNMI) THEN
      CALL GPRCP(NPROMA,KST,KEND,NFLEVG,PQ=PGFLT95(1,1,YYTGFLT95%M_Q),&
       &PCP=PRCP95(1,1,YYTRCP95%M_CP),PR=PRCP95(1,1,YYTRCP95%M_R))
    ENDIF

!*       3.2.5  Compute quantities for NH model.

    IF(LNHDYN.AND.LSIMPH) THEN
      DO JLEV=1,NFLEVG
        DO JROF=KST,KEND
          PRRED95(JROF,JLEV)=PRCP95(JROF,JLEV,YYTRCP95%M_R)/(1.0_JPRB+PGMVT95(JROF,JLEV,YYTGMVT95%M_SPD)&
           & *SITLAF(JLEV)/PRE95F(JROF,JLEV))
        ENDDO
      ENDDO
    ENDIF

!*       3.2.7  Integrate Hydrostatics
!               Computes the geopotential height "gz" and its gradient.

    IF (LSIMPH.AND..NOT.LDLADNMI) THEN
      PHI95(KST:KEND,NFLEVG)=POROG(KST:KEND)
    ENDIF

    IF(LNHDYN) THEN
      IF(LSIMPH) THEN
        CALL GPGEO(NPROMA,KST,KEND,NFLEVG,&
         & PHI95,PHIF95,PGMVT95(1,1,YYTGMVT95%M_T),PRRED95,PXYB95(1,1,YYTXYB95%M_LNPR),PXYB95(1,1,YYTXYB95%M_ALPH))
      ENDIF
    ELSE
      IF (LSIMPH.AND..NOT.LDLADNMI) THEN
        CALL GPGEO(NPROMA,KST,KEND,NFLEVG,&
         & PHI95,PHIF95,PGMVT95(1,1,YYTGMVT95%M_T),PRCP95(1,1,YYTRCP95%M_R),&
         & PXYB95(1,1,YYTXYB95%M_LNPR),PXYB95(1,1,YYTXYB95%M_ALPH))
      ENDIF
    ENDIF

  ENDIF

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPG5_GP',1,ZHOOK_HANDLE)
END SUBROUTINE CPG5_GP
