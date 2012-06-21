#ifdef RS6K
@PROCESS NOCHECK
#endif
SUBROUTINE CPG_DYN_TL( &
 ! --- INPUT ----------------------------------------------------------
 & CDCONF, &
 & KST,KEND,KSTGLO, &
 & LDLADNMI, &
 & PDT, &
 & PGM,PRCORI,PGOMVRL,PGOMVRM,PRATATX,PRATATH, &
 & POROG,POROGL,POROGM,POROGLL,POROGMM,POROGLM, &
 & PRE0,PRE0F,PDELP0,PRDELP0,PLNPR0,PALPH0, &
 & PLHU0,PLHV0, &
 & PHI0,PHIF0,PCP0,PR0, &
 & PKAP0,PRRED0,PRTR0,PEVEL0,PVVEL0,PSDVBC0,PKENE0, &
 & PSGRTL,PSGRTM,PGPHL,PGPHM,PGRAWL,PGRAWM, &
 & PLNPR9, &
 & PLHU9,PLHV9, &
 & PGFL,&
 ! --- INPUT/OUTPUT ---------------------------------------------------
 & PGMV,PGMVS,&
 & PGPNH,PB1,PB2,PGMVT1,PGMVT1S,PGFLT1, &
 ! --- OUTPUT ---------------------------------------------------------
 & PD3Y0, &
 ! --- TRAJECTORY-INPUT -----------------------------------------------
 & PRE5,PRE5F,PDELP5,PRDELP5,PLNPR5,PALPH5, &
 & PLHU5,PLHV5, &
 & PHI5,PHIF5, &
 & PCP5,PR5,PKAP5,PRRED5,PRTR5, &
 & PEVEL5,PVVEL5,PSDVBC5, &
 & PSGRT5L,PSGRT5M,PGPHL5,PGPHM5,PGRAWL5,PGRAWM5, &
 & PGP5CST,PGPNH5,&
 & PUT95,PVT95,PTT95, &
 & PSPDT95,PSVDT95,PDIVT95,PLNPR95, &
 & PLHU95,PLHV95, &
 ! --- TRAJECTORY-INOUT -----------------------------------------------
 & PEDOTT95,PUNLT95,PVNLT95,PTNLT95,PSPNLT95, &
 & PB15,PGMV5,PGMV5S,PGFL5, &
 ! --- TRAJECTORY-OUTPUT ----------------------------------------------
 & PD3Y5, &
 ! --- INPUT-TEST -----------------------------------------------------
 & CDLOCK)

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK

USE YOMDIM   , ONLY : NFLSA    ,NFLEVG   ,NPROMA   ,NPROMNH  ,NFGPNH  
USE YOMDIMT  , ONLY : NPROMT
USE YOMCT0   , ONLY : LSLAG    ,LNHDYN   ,LTWOTL   ,LPC_OLD  ,LPC_FULL 
USE YOMCT3   , ONLY : NSTEP
USE YOMDYN   , ONLY : NCURRENT_ITER  
USE YOMSC2   , ONLY : NFLDSLB2 ,NFLDSLB1,NFLDSLB15
USE YOPHLC   , ONLY : LSPHLC
USE YOM_YGFL , ONLY : YGFL
USE YOMGMV   , ONLY : NDIMGMV,NDIMGMVS,YT0,YT9,YT5,YT1
USE YOMTRSL  , ONLY : NTRSLTYPE
USE YOMPHY   , ONLY : LMPHYS
USE YOEPHY   , ONLY : LEPHYS
USE PTRSLB1  , ONLY : MSLB1U9  ,MSLB1V9  ,MSLB1T9  ,MSLB1GFL9 ,MSLB1C9  ,&
 & MSLB1U0  ,MSLB1V0  ,MSLB1T0  ,MSLB1SP9 ,&
 & MSLB1UR0 ,MSLB1VR0 ,MSLB1WR0 ,MSLB1UR9 ,MSLB1VR9 ,&
 & MSLB1UP9 ,MSLB1VP9 ,MSLB1TP9 ,MSLB1GFLP9  
USE PTRSLB15 , ONLY : MSLB1U95 ,MSLB1V95 ,MSLB1T95 ,MSLB1GFL95,MSLB1C95 ,&
 & MSLB1U05 ,MSLB1V05 ,MSLB1T05 ,MSLB1SP95,&
 & MSLB1UR05,MSLB1VR05,MSLB1WR05,MSLB1UR95,MSLB1VR95  
USE PTRSLB2  , ONLY : MSLB2USI ,MSLB2VSI ,MSLB2TSI ,&
 & MSLB2SPSI,MSLB2PDSI,MSLB2VDSI,&
 & MSLB2U15 ,MSLB2V15 ,MSLB2T15 ,MSLB2Q15 ,MSLB2URL ,MSLB2VRL ,MSLB2WRL ,&
 & MSLB2URL5,MSLB2VRL5,MSLB2WRL5
USE PTRGPNH  , ONLY : &
 & MGPNH_Y  ,MGPNH_GL ,MGPNH_GM ,MGPNH_RR ,&
 & MGPNH_Y5 ,MGPNH_GL5,MGPNH_GM5,MGPNH_RR5
USE TRAJ_CONST, ONLY: MVFITM5
USE TRAJ_DATA, ONLY: NTRAJ_CST
USE TRAJ_SEMILAG, ONLY : GET_TRAJ_SLAG

#ifdef DOC
!**** *CPG_DYN_TL* - Tan. lin. grid point calculations: non lagged dynamics.

!     Purpose.
!     --------
!           Tan. lin. grid point calculations: non lagged dynamics
!           + simple physics.

!**   Interface.
!     ----------
!        *CALL* *CPG_DYN_TL(...)*

!        Explicit arguments :
!        --------------------

!     INPUT:
!     ------
!        CDCONF    : configuration.
!        KST       : first element of work.
!        KEND      : last element of work.
!        KSTGLO    : global offset.
!        LDLADNMI  : .T. if adiabatic NNMI iteration.
!        PDT       : For a leap-frog scheme (three time level scheme):
!                   'dt' at the first time-step, '2 dt' otherwise.
!                    For a 2TL SL scheme: timestep 'dt'.
!        PGM       : mapping factor.
!        PRCORI    : Coriolis parameter "f = 2 Omega sin(theta)".
!        PGOMVRL   : zonal component of "2 Omega vec a k".
!        PGOMVRM   : meridian component of "2 Omega vec a k".
!        PRATATX   : spherical geometry: zero
!                    plane geometry: 2 S (sin(theta) - K_L)/(a cos(theta))
!                    Used for curvature terms.
!        PRATATH   : spherical geometry: 2 tan(theta_bne)/a
!                    (theta_bne = tilted but not stretched sphere latitude)
!                    plane geometry: 2 C (sin(theta) - K_L)/(a cos(theta))
!                    Used for curvature terms.
!        POROG     : surface orography.
!        POROGL    : zonal component of "rssavnabla(surf orography)"
!        POROGM    : meridian component of "rssavnabla(surf orography)"
!        POROGLL   : second order zonal semi-reduced der. of the orography.
!        POROGMM   : second order merid semi-reduced der. of the orography.
!        POROGLM   : second order crossed semi-reduced der. of the orography.
!        PRE0      : hydrostatic pressure "prehyd" on interlayers at time t.
!        PRE0F     : hydrostatic pressure "prehyd" on layers at time t.
!        PDELP0    ! hydrostatic pressure depth of layers at t.
!        PRDELP0   : 1/(hydrostatic pressure depth of layers) at t.
!        PLNPR0    : "delta" on layers at time t.
!        PALPH0    : "alpha" on layers at time t.
!        PLHU0     : zonal wind time t on interlayers.
!        PLHV0     : meridian wind time t on interlayers.
!        PHI0      : geopotential height "gz" at t on interlayers.
!        PHIF0     : geopotential height "gz" at t on layers.
!        PCP0      : "cp" at t.
!        PR0       : air constant "R" at t.
!        PKAP0     : "kappa = R/cp" at t.
!        PRRED0    : reduced gas constant by (1.+Prond) in NH at t.
!        PRTR0     : PRRED0*"T" at t.
!        PEVEL0    : "etadot d prehyd / d eta" at t.
!                    On interlayers (resp. layers) if LVERTFE=F (resp. T).
!        PVVEL0    : "omega/prehyd" on layers at t.
!        PSDVBC0   : vertical integral of divergence computed in "gpcty",
!                    including the "lrubc" and "delta m=1" contributions
!                    of "etadot d prehyd / d eta".
!        PKENE0    : kinetic energy at t.
!        PSGRTL    : semi-reduced zonal component of the pressure force grad.
!        PSGRTM    : semi-reduced merid. component of the pressure force grad.
!        PGPHL     : semi-reduced zonal component of "gz" gradient
!                    on interlayers.
!        PGPHM     : semi-reduced meridian component of "gz" gradient
!                    on interlayers.
!        PGRAWL    : semi-reduced zonal component of "gw" gradient
!                    on interlayers.
!        PGRAWM    : semi-reduced meridian component of "gw" gradient
!                    on interlayers.
!        PLNPR9    : "delta" on layers at time t-dt.
!        PLHU9     : zonal wind time t-dt on interlayers.
!        PLHV9     : meridian wind time t-dt on interlayers.
!        PGFL      : unified_treatment grid-point fields at t.

!     INPUT/OUTPUT:
!     -------------
!        PGMV      : GMV variables at t-dt and t.
!        PGMVS     : GMVS variables at t-dt and t.
!        PGPNH     : buffer containing some fields used only in the NH model.
!        PB1       : "SLBUF1" buffer.
!        PB2       : "SLBUF2" buffer.
!        PGMVT1    : GMV variables at t+dt.
!        PGMVT1S   : GMVS variables at t+dt.
!        PGFLT1    : t+dt term for the unified_treatment of grid-point fields
!                    (as input contains the non lagged physics).

!     OUTPUT:
!     -------
!       PD3Y0      : term 'Y' at t.

!     TRAJECTORY (INPUT):
!     -------------------
!       PRE5,PRE5F,PDELP5,PRDELP5,PLNPR5,PALPH5,
!       PLHU5,PLHV5,
!       PHI5,PHIF5,
!       PCP5,PR5,PKAP5,PRRED5,PRTR5,
!       PEVEL5,PVVEL5,PSDVBC5,
!       PSGRT5L,PSGRT5M,PGPHL5,PGPHM5,PGRAWL5,PGRAWM5,
!       PGP5CST,PGPNH5,
!       PUT95,PVT95,PTT95,
!       PSPDT95,PSVDT95,PDIVT95,PLNPR95,
!       PLHU95,PLHV95,
!       They are computed in CPG5_GP, see in CPG5_GP for comments.

!     TRAJECTORY (INOUT):
!     -------------------
!       PEDOTT95  : etadot at t-dt (trajectory).
!       PUNLT95   : nonlinear term in U-equn at t-dt (trajectory).
!       PVNLT95   : nonlinear term in V-equn at t-dt (trajectory).
!       PTNLT95   : nonlinear term in T-equn at t-dt (trajectory).
!       PSPNLT95  : nonlinear term in continuity equn at t-dt (trajectory).
!       PB15      : Semi-Lagrangian buffer 15 (cf. PB1 but for trajectory).
!       PGMV5     : GMV variables at t-dt and t (trajectory).
!       PGMV5S    : GMVS variables at t-dt and t (trajectory).
!       PGFL5     : GFL variables at t-dt and t (trajectory).

!     TRAJECTORY (OUTPUT):
!     --------------------
!       PD3Y5     : term 'Y' at t (trajectory).

!     INPUT-TEST:
!     -----------
!       CDLOCK     : contains the name of the current subroutine;
!                    is used to check the number of dummy arguments.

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

! Modifications
! -------------
!   Original     : 12 Jul 2004.
! End Modifications
!------------------------------------------------------------------------------
#endif

IMPLICIT NONE

CHARACTER(LEN=1)  ,INTENT(IN)       :: CDCONF
INTEGER(KIND=JPIM),INTENT(IN)       :: KST
INTEGER(KIND=JPIM),INTENT(IN)       :: KEND
INTEGER(KIND=JPIM),INTENT(IN)       :: KSTGLO
LOGICAL           ,INTENT(IN)       :: LDLADNMI
REAL(KIND=JPRB)   ,INTENT(IN)       :: PDT
REAL(KIND=JPRB)   ,INTENT(IN)       :: PGM(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PRCORI(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PGOMVRL(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PGOMVRM(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PRATATX(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PRATATH(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)       :: POROG(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)       :: POROGL(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)       :: POROGM(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)       :: POROGLL(NPROMNH)
REAL(KIND=JPRB)   ,INTENT(IN)       :: POROGMM(NPROMNH)
REAL(KIND=JPRB)   ,INTENT(IN)       :: POROGLM(NPROMNH)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PRE0(NPROMA,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PRE0F(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PDELP0(NPROMA,0:NFLEVG+1)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PRDELP0(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PLNPR0(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PALPH0(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PLHU0(NPROMNH,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PLHV0(NPROMNH,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PHI0(NPROMA,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PHIF0(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PCP0(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PR0(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PKAP0(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PRRED0(NPROMNH,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PRTR0(NPROMNH,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PEVEL0(NPROMA,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PVVEL0(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PSDVBC0(NPROMA,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PKENE0(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PSGRTL(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PSGRTM(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PGPHL(NPROMNH,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PGPHM(NPROMNH,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PGRAWL(NPROMNH,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PGRAWM(NPROMNH,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PLNPR9(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PLHU9(NPROMNH,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PLHV9(NPROMNH,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PGFL(NPROMA,NFLEVG,YGFL%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PGMV(NPROMA,NFLEVG,NDIMGMV)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PGMVS(NPROMA,NDIMGMVS)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PGPNH(NPROMA,NFGPNH)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PB1(NPROMA,NFLDSLB1)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PB2(NPROMA,NFLDSLB2)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PGMVT1(NPROMA,NFLEVG,YT1%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PGMVT1S(NPROMA,YT1%NDIMS)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PGFLT1(NPROMA,NFLEVG,YGFL%NDIM1)
REAL(KIND=JPRB)   ,INTENT(OUT)      :: PD3Y0(NPROMNH,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PRE5(NPROMA,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PRE5F(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PDELP5(NPROMA,0:NFLEVG+1)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PRDELP5(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PLNPR5(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PALPH5(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PLHU5(NPROMNH,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PLHV5(NPROMNH,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PHI5(NPROMA,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PHIF5(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PCP5(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PR5(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PKAP5(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PRRED5(NPROMNH,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PRTR5(NPROMNH,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PEVEL5(NPROMA,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PVVEL5(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PSDVBC5(NPROMA,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PSGRT5L(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PSGRT5M(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PGPHL5(NPROMA,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PGPHM5(NPROMA,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PGRAWL5(NPROMNH,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PGRAWM5(NPROMNH,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PGP5CST(NPROMA,NTRAJ_CST)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PGPNH5(NPROMA,NFGPNH)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PUT95(NPROMT,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PVT95(NPROMT,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PTT95(NPROMT,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PSPDT95(NPROMNH,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PSVDT95(NPROMNH,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PDIVT95(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PLNPR95(NPROMT,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PLHU95(NPROMNH,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PLHV95(NPROMNH,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PEDOTT95(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PUNLT95(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PVNLT95(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PTNLT95(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PSPNLT95(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PB15(NPROMA,NFLDSLB15)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PGMV5(NPROMA,NFLEVG,YT5%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PGMV5S(NPROMA,YT5%NDIMS)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PGFL5(NPROMA,NFLEVG,YGFL%NDIM5)
REAL(KIND=JPRB)   ,INTENT(OUT)      :: PD3Y5(NPROMNH,NFLEVG)
CHARACTER(LEN=10) ,INTENT(IN)       :: CDLOCK

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IBLK
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "cpdyntl.intfb.h"
#include "gnhdyntl.intfb.h"
#include "gnhsimtl.intfb.h"
#include "lacdyntl.intfb.h"
#include "vdiflcztl.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPG_DYN_TL',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'CPG_DYN_TL') CALL ABOR1('CPG_DYN_TL: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    NHS iteration: corrective step for LPC_OLD.
!              -------------------------------------------

IF (NCURRENT_ITER > 0 .AND. LPC_OLD) THEN

  CALL GNHSIMTL(KST,KEND,&
   & POROGL,POROGM,&
   & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),&
   & PGMV(1,1,YT0%MSVD),&
   & PLHU0,PLHV0,PLNPR0,&
   & PGPNH(1,MGPNH_Y),PGPNH(1,MGPNH_RR),PGPNH(1,MGPNH_GL),PGPNH(1,MGPNH_GM),&
   & PGMVT1(1,1,YT1%MSPD),&
   & PGMV5(1,1,YT5%MU),PGMV5(1,1,YT5%MV),PGMV5(1,1,YT5%MT),&
   & PGMV5(1,1,YT5%MSVD),&
   & PLHU5,PLHV5,PLNPR5,&
   & PGPNH5(1,MGPNH_Y5),PGPNH5(1,MGPNH_RR5),PGPNH5(1,MGPNH_GL5),&
   & PGPNH5(1,MGPNH_GM5))  

ENDIF

!     ------------------------------------------------------------------

!*       2.    Semi-lagrangian scheme 
!              -----------------------

!* Cases nsiter=0, predictor for lpc_old, predictor and corrector for lpc_full.

IF(LSLAG.AND.((NCURRENT_ITER == 0).OR.(NCURRENT_ITER > 0 .AND. LPC_FULL))) THEN

!*       2.1   Semi-lagrangian dynamics (not lagged part).

  CALL LACDYNTL(CDCONF,NPROMA,&
   & KST,KEND,PDT,&
   & PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),&
   & PUT95,PVT95,&
   & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),PGFL,&
   & PGMV(1,1,YT0%MDIV),PGMVS(1,YT0%MSP),PGMV(1,1,YT0%MTL),PGMV(1,1,YT0%MTM),&
   & PGMVS(1,YT0%MSPL),PGMVS(1,YT0%MSPM),&
   & PRE0,&
   & PKAP0,&
   & PDELP0,PRDELP0,PEVEL0,PVVEL0,PSGRTL,PSGRTM,&
   & PGMV5(1,1,YT5%MU),PGMV5(1,1,YT5%MV),PGMV5(1,1,YT5%MT),PGFL5,&
   & PGMV5(1,1,YT5%MDIV),PGMV5S(1,YT5%MSP),PGMV5(1,1,YT5%MTL),&
   & PGMV5(1,1,YT5%MTM),PGMV5S(1,YT5%MSPL),PGMV5S(1,YT5%MSPM),&
   & PRE5,PKAP5,PDELP5,PRDELP5,PEVEL5,PVVEL5,&
   & PSGRT5L,PSGRT5M,&
   & PGM,PRCORI,PGOMVRL,PGOMVRM,&
   & POROG,POROGL,POROGM,&
   & PGMV(1,1,YT9%MEDOT),PGMV(1,1,YT9%MUNL),PGMV(1,1,YT9%MVNL),&
   & PGMV(1,1,YT9%MTNL),PGMV(1,1,YT9%MSPNL),&
   & PEDOTT95,PUNLT95,PVNLT95,PTNLT95,PSPNLT95,&
   & PB1(1,MSLB1U9),PB1(1,MSLB1V9),PB1(1,MSLB1T9),&
   & PB1(1,MSLB1GFL9),&
   & PB1(1,MSLB1C9),&
   & PB15(1,MSLB1U95),PB15(1,MSLB1V95),PB15(1,MSLB1T95),&
   & PB15(1,MSLB1GFL95),PB15(1,MSLB1C95),&
   & PB1(1,MSLB1U0),PB1(1,MSLB1V0),PB1(1,MSLB1T0),&
   & PB1(1,MSLB1SP9),&
   & PB15(1,MSLB1U05),PB15(1,MSLB1V05),PB15(1,MSLB1T05),&
   & PB15(1,MSLB1SP95),&
   & PGMVT1(1,1,YT1%MU),PGMVT1(1,1,YT1%MV),PGMVT1(1,1,YT1%MT),&
   & PGMVT1S(1,YT1%MSP),&
   & PB2(1,MSLB2U15),PB2(1,MSLB2V15),&
   & PB1(1,MSLB1UR0),PB1(1,MSLB1VR0),PB1(1,MSLB1WR0),&
   & PB1(1,MSLB1UR9),PB1(1,MSLB1VR9),&
   & PB2(1,MSLB2USI),PB2(1,MSLB2VSI),PB2(1,MSLB2TSI),&
   & PB2(1,MSLB2SPSI),&
   & PB15(1,MSLB1UR05),PB15(1,MSLB1VR05),PB15(1,MSLB1WR05),&
   & PB15(1,MSLB1UR95),PB15(1,MSLB1VR95),&
   & PB1(1,MSLB1UP9),PB1(1,MSLB1VP9),PB1(1,MSLB1TP9),&
   & PB1(1,MSLB1GFLP9),&
   & PB2(1,MSLB2URL),PB2(1,MSLB2VRL),PB2(1,MSLB2WRL),&
   & PB2(1,MSLB2URL5),PB2(1,MSLB2VRL5),PB2(1,MSLB2WRL5),&
   & 'LACDYNTL')  

!*       2.2   simplified physics.

  IF ((.NOT.LDLADNMI).AND.((.NOT.LMPHYS).OR.LEPHYS).AND.LSPHLC) THEN
    IF (LTWOTL) THEN
      CALL VDIFLCZTL (KST,KEND,NPROMA,NFLEVG,&
       & PDT,&
       & PGP5CST(1,MVFITM5 ),&
       & PHI5,PHIF5,PCP5,PR5,PRDELP5,&
       & PGMV5(1,1,YT5%MU),PGMV5(1,1,YT5%MV),PGMV5(1,1,YT5%MT),PRE5,&
       & PHI0,PHIF0,PCP0,PR0,PRDELP0,&
       & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),PRE0,&
       & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),&
       & PGMVT1(1,1,YT1%MU),PGMVT1(1,1,YT1%MV),PGMVT1(1,1,YT1%MT))
    ELSE
      CALL VDIFLCZTL (KST,KEND,NPROMA,NFLEVG,&
       & PDT,&
       & PGP5CST(1,MVFITM5 ),&
       & PHI5,PHIF5,PCP5,PR5,PRDELP5,&
       & PGMV5(1,1,YT5%MU),PGMV5(1,1,YT5%MV),PGMV5(1,1,YT5%MT),PRE5,&
       & PHI0,PHIF0,PCP0,PR0,PRDELP0,&
       & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),PRE0,&
       & PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),PGMV(1,1,YT9%MT),&
       & PGMVT1(1,1,YT1%MU),PGMVT1(1,1,YT1%MV),PGMVT1(1,1,YT1%MT))
    ENDIF
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       3.    Eulerian scheme.
!              ----------------

!* Cases nsiter=0, predictor for lpc_old, predictor and corrector for lpc_full.

IF (&
 & .NOT.LSLAG.AND.((NCURRENT_ITER == 0).OR.(NCURRENT_ITER > 0 .AND. LPC_FULL))&
 & ) THEN

  IF(LNHDYN) THEN

!*       3.1   Eulerian NH dynamics (not lagged part).

    CALL GNHDYNTL(CDCONF,&
     & NPROMA,KST,KEND,PDT,&
     & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),&
     & PGFL,&
     & PGMV(1,1,YT0%MVOR),PGMV(1,1,YT0%MDIV),&
     & PGMV(1,1,YT0%MUL),PGMV(1,1,YT0%MVL),PGMV(1,1,YT0%MTL),&
     & PGMVS(1,YT0%MSPL),POROGL,POROGM,&
     & PGMV(1,1,YT0%MTM),PGMVS(1,YT0%MSPM),POROGLL,POROGMM,POROGLM,&
     & PGMV(1,1,YT0%MSPD),PGMV(1,1,YT0%MSVD),&
     & PRRED0,PLHU0,PLHV0,&
     & PGMV(1,1,YT0%MSPDL),PGMV(1,1,YT0%MSPDM),&
     & PGMV(1,1,YT0%MSVDL),PGMV(1,1,YT0%MSVDM),&
     & PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),&
     & PGMV(1,1,YT9%MDIV),PGMV(1,1,YT9%MT),&
     & PGMV(1,1,YT9%MSPD),PGMV(1,1,YT9%MSVD),&
     & PLHU9,PLHV9,&
     & PGMV(1,1,YT9%MTL),PGMVS(1,YT9%MSPL),&
     & PGMV(1,1,YT9%MSPDL),PGMV(1,1,YT9%MSVDL),&
     & PGMV(1,1,YT9%MTM),PGMVS(1,YT9%MSPM),&
     & PGMV(1,1,YT9%MSPDM),PGMV(1,1,YT9%MSVDM),&
     & PRCORI,PGM,PRATATH,PRATATX,PSDVBC0,PKENE0,PEVEL0,PVVEL0,&
     & PSGRTL,PSGRTM,PGPHL,PGPHM,PGRAWL,PGRAWM,&
     & PRE0,PRE0F,PRDELP0,PLNPR0,PLNPR9,PALPH0,&
     & PRTR0,PKAP0,&
     & PGMVT1(1,1,YT1%MU) ,PGMVT1(1,1,YT1%MV) ,PGMVT1(1,1,YT1%MT),&
     & PGFLT1,&
     & PGMVT1(1,1,YT1%MSPD),PGMVT1(1,1,YT1%MSVD),PGMVT1S(1,YT1%MSP),&
     & PD3Y0,&
     & PB2(1,MSLB2USI),PB2(1,MSLB2VSI),PB2(1,MSLB2TSI),&
     & PB2(1,MSLB2SPSI),PB2(1,MSLB2PDSI),PB2(1,MSLB2VDSI),&
     & PGMV5(1,1,YT5%MU),PGMV5(1,1,YT5%MV),PGMV5(1,1,YT5%MT),&
     & PGFL5,PGMV5(1,1,YT5%MVOR),PGMV5(1,1,YT5%MDIV),&
     & PGMV5(1,1,YT5%MUL),PGMV5(1,1,YT5%MVL),PGMV5(1,1,YT5%MTL),&
     & PGMV5(1,1,YT5%MTM),&
     & PGMV5(1,1,YT5%MSPD),PGMV5(1,1,YT5%MSVD),PRRED5,PLHU5,PLHV5,&
     & PGMV5(1,1,YT5%MSPDL),PGMV5(1,1,YT5%MSPDM),&
     & PGMV5(1,1,YT5%MSVDL),PGMV5(1,1,YT5%MSVDM),&
     & PUT95,PVT95,PDIVT95,PTT95,PSPDT95,PSVDT95,PLHU95,PLHV95,&
     & PSDVBC5,PEVEL5,PVVEL5,PGPHL5,PGPHM5,PGRAWL5,PGRAWM5,&
     & PRE5,PRE5F,PRDELP5,PLNPR5,PLNPR95,PALPH5,PRTR5,PKAP5,&
     & PD3Y5 )  

  ELSE

!*       3.2   Eulerian hydrostatic dynamics (not lagged part).

    CALL CPDYNTL(CDCONF,&
     & KST,KEND,PDT,&
     & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),&
     & PGMV(1,1,YT0%MVOR),PGMV(1,1,YT0%MDIV),&
     & PGMV(1,1,YT0%MUL),PGMV(1,1,YT0%MVL),&
     & PGMV(1,1,YT0%MTL),PGMV(1,1,YT0%MTM),&
     & PGMVS(1,YT0%MSPL),PGMVS(1,YT0%MSPM),&
     & PGFL,&
     & PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),&
     & PGMV(1,1,YT9%MDIV),PGMV(1,1,YT9%MTL),PGMV(1,1,YT9%MTM),&
     & PGMVS(1,YT9%MSPL),PGMVS(1,YT9%MSPM),&
     & PRCORI,PGM,PRATATH,PRATATX,&
     & PSDVBC0,PKENE0,PEVEL0,PVVEL0,PSGRTL,PSGRTM,&
     & PRE0,PRDELP0,PKAP0,&
     & PGMVT1(1,1,YT1%MU),PGMVT1(1,1,YT1%MV),PGMVT1(1,1,YT1%MT),&
     & PGMVT1S(1,YT1%MSP),PGFLT1,&
     & PB2(1,MSLB2USI),PB2(1,MSLB2VSI),PB2(1,MSLB2TSI),PB2(1,MSLB2SPSI),&
     & PGMV5(1,1,YT5%MU),PGMV5(1,1,YT5%MV),PGMV5(1,1,YT5%MT),&
     & PGMV5(1,1,YT5%MVOR),PGMV5(1,1,YT5%MDIV),&
     & PGMV5(1,1,YT5%MUL),PGMV5(1,1,YT5%MVL),&
     & PGMV5(1,1,YT5%MTL),PGMV5(1,1,YT5%MTM),&
     & PGFL5,&
     & PSDVBC5,PEVEL5,PVVEL5,PRE5,PRDELP5,PKAP5,&
     & 'CPDYNTL')  
  ENDIF

!*       3.3   Simple physics.

  IF ((.NOT.LDLADNMI).AND.((.NOT.LMPHYS).OR.LEPHYS).AND.LSPHLC) THEN
! IF ((.NOT.LDLADNMI).AND.(.NOT.(LMPHYS.OR.LEPHYS)).AND.LSPHLC) THEN
    CALL VDIFLCZTL (KST,KEND,NPROMA,NFLEVG,&
     & PDT,&
     & PGP5CST(1,MVFITM5 ),&
     & PHI5,PHIF5,PCP5,PR5,PRDELP5,&
     & PGMV5(1,1,YT5%MU),PGMV5(1,1,YT5%MV),PGMV5(1,1,YT5%MT),PRE5,&
     & PHI0,PHIF0,PCP0,PR0,PRDELP0,&
     & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),PRE0,&
     & PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),PGMV(1,1,YT9%MT),&
     & PGMVT1(1,1,YT1%MU),PGMVT1(1,1,YT1%MV),PGMVT1(1,1,YT1%MT))  
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!        4.    Read elements for semi-lagrangian trajectory into PB.
!              -----------------------------------------------------

IF (NTRSLTYPE == 2) THEN
  IBLK=(KSTGLO-1)/NPROMA+1
  CALL GET_TRAJ_SLAG(&
   & PB15(1,MSLB1U95+1-NFLSA),PB15(1,MSLB1V95+1-NFLSA),&
   & PB15(1,MSLB1T95+1-NFLSA),PB15(1,MSLB1GFL95-NFLSA),&
   & PB15(1,MSLB1C95+1-NFLSA),&
   & PB15(1,MSLB1U05+1-NFLSA),PB15(1,MSLB1V05+1-NFLSA),&
   & PB15(1,MSLB1T05+1-NFLSA),&
   & PB2(1,MSLB2U15),PB2(1,MSLB2V15),&
   & PB2(1,MSLB2T15),PB2(1,MSLB2Q15),&
   & PB15(1,MSLB1UR05+1-NFLSA),PB15(1,MSLB1VR05+1-NFLSA),&
   & PB15(1,MSLB1WR05+1-NFLSA),&
   & PB2(1,MSLB2URL5),PB2(1,MSLB2VRL5),PB2(1,MSLB2WRL5),PB15(1,MSLB1SP95),&
   & NSTEP,IBLK,KST,KEND)  
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPG_DYN_TL',1,ZHOOK_HANDLE)
END SUBROUTINE CPG_DYN_TL
