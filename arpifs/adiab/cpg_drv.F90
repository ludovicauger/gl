#ifdef RS6K
@PROCESS NOCHECK
#endif
SUBROUTINE CPG_DRV(&
 !---------------------------------------------------------------------
 ! - INPUT .
 & CDCONF,LD_DFISTEP,YDGSGEOM,YDCSGEOM,YDOROG,YDSL,LDRETCFOU,LDWRTCFOU0,KGPCOMP, &
 & PGFLSLP,PSAVTEND,PGMVTNDHD_DDH,PGFLTNDHD_DDH,PGPSDT2D, &
 !---------------------------------------------------------------------
 ! - INPUT/OUTPUT .
 & PGMV,PGMVS,PGFL,PGFLPC,PGFLPT, &
 & PSP_SB,PSP_SG,PSP_RR,PSD_VF,PSD_VP,PSD_VV,PSD_VH,PSD_VA,PSD_VC, &
 & PSD_VD,PSD_SFL,PSD_SFO,PSD_XA, &
 & PEMTD,PEMTU,PTRSW,PRMOON,PGMVTNDSI_DDH, &
 & PGDEOSI,PGUEOSI,PGMU0,PGMU0_MIN,PGMU0_MAX, &
 & PGDEOTI,PGDEOTI2,PGUEOTI,PGUEOTI2,PGEOLT,PGEOXT, &
 & PGRPROX,PGMIXP,PGFLUXC,PGRSURF, &
 !---------------------------------------------------------------------
 ! - OUTPUT .
 & PB1,PB2,PGMVT1,PGMVT1S,PGFLT1,PEXTRA, &
 & PGMVTNDSL_DDH,PGFLTNDSL_DDH,PTRAJEC)

!**** *CPG_DRV* - Grid point calculations driver routine.

!     Purpose.
!     --------
!           Do the parallel loop calling CPG, the grid point calculations.

!**   Interface.
!     ----------
!        *CALL* *CPG_DRV(...)*

!        Explicit arguments :
!        --------------------

!     INPUT:
!     ------
!        CDCONF       : configuration of work
!        LD_DFISTEP   : T if work - dfi
!        YDGSGEOM     : grid point geometry.
!        YDCSGEOM     : transformed sphere definition.
!        YDOROG       : grid point orography.
!        YDSL         : SL_STRUCT definition
!        LDRETCFOU    : .T. -> CPPFTTCINV is called under MF_PHYS.
!        LDWRTCFOU0   : .T. -> CPPFTTCDIR is called under MF_PHYS.
!        KGPCOMP      : total number of grid points:
!                       ndglg*ndlon in global / ndguxg*ndlon in LAM
!                       used for model computations.
!        PGFLSLP      : GFL array for use in semi-lagrangian physics
!        PSAVTEND     : tendencies buffer for split ECMWF physics.
!        PGMVTNDHD_DDH: tendencies of horizontal diffusion scheme for GMV.
!        PGFLTNDHD_DDH: tendencies of horizontal diffusion for spectrally treated GFL.
!        PGPSDT2D     : cf. YGPSDT%GP2D in YOMSPSDT (buffer for stochastic physics).

!     INPUT/OUTPUT:
!     -------------
!        PGMV         : upper air GMV variables at t and t-dt.
!        PGMVS        : surface GMV variables at t and t-dt.
!        PGFL         : unified_treatment grid-point fields at t
!        PGFLPC       : unified_treatment grid-point fields at t (3TL PC only)
!        PGFLPT       : tendency of X variable from phy.
!        PSP_SB       : soil prognostic quantities for the different reservoirs
!        PSP_SG       : surface snow prognostic quantities
!        PSP_RR       : surface prognostic quantities 
!        PSD_VF       : climatological/geographical diagnostic fields
!        PSD_VP       : deep soil diagnostic fields
!        PSD_VV       : vegetation diagnostic fields
!        PSD_VH       : convective cloud diagnostic fields
!        PSD_VA       : aerosol diagnostic fields
!        PSD_VC       : climatological ozone profiles diagnostic fields
!        PSD_VD       : diagnostic fields
!        PSD_SFL      : SFLUX diagnostic fields
!        PSD_SFO      : SFORC diagonstic fields
!        PEMTD        : downward longwave emissivity
!        PEMTU        : upward longwave emissivity
!        PTRSW        : shortwave transmissivity
!        PRMOON       : Moon radiation
!        PGMVTNDSI_DDH: tendencies of semi-implicit scheme.
!        PGDEOSI      : DESCENDING INCREMENTAL OPTICAL DEPTHS, SOLAR
!        PGUEOSI      : ASCENDING  INCREMENTAL OPTICAL DEPTHS, SOLAR
!        PGMU0        : COSINE OF SOLAR ZENITH ANGLE, APPROXIMATE ACTUAL VALUE
!        PGMU0_MIN    : COSINE OF SOLAR ZENITH ANGLE, MIN VALUE
!        PGMU0_MAX    : COSINE OF SOLAR ZENITH ANGLE, MAX VALUE
!        PGDEOTI      : descending incremental optical depths, dB/dT(T0) weights
!        PGDEOTI2     : descending incremental optical depths, B weights with
!                       linear T_e correction
!        PGUEOTI      : ascending incremental optical depths, dB/dT(T0) weights
!        PGUEOTI2     : ascending incremental optical depths, B weights with
!                       linear T_e correction
!        PGEOLT       : local optical depths, dB/dT(T0) weights
!        PGEOXT       : maximum optical depths for EBL-EAL, dB/dT(T0) weights
!        PGRPROX      : correction term for adjacent exchanges
!        PGMIXP       : non-statistical weights for bracketing
!        PGFLUXC      : out of bracket part of EBL, resp. EBL-EAL flux
!        PGRSURF      : corrective ratio for surface CTS contribution

!     OUTPUT:
!     -------
!        PB1          : "SLBUF1" buffer for interpolations in SL scheme.
!        PB2          : "SLBUF2" buffer.
!        PGMVT1       : upper air GMV variables buffer.
!        PGMVT1S      : surface GMV variables buffer.
!        PGFLT1       : GFL variables buffer.
!        PEXTRA       : additional quantity for diagnostics.
!        PGMVTNDSL_DDH: GMV(t+dt,F)-GMV(t or t-dt,O) for DDH
!        PGFLNDSL_DDH : GFL(t+dt,F)-GFL(t or t-dt,O) for DDH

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
!      Tomas Wilhelmsson  *ECMWF*
!      Original : 2012-03-06 Created from CPG.

! Modifications
! -------------
!     T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!     F. Vana  28-Nov-2013 : Redesigned trajectory handling.
!   2013-11, J. Masek: Passing intermittency arrays for ACRANEB2.
! End Modifications
!-------------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDIMF  , ONLY : YRDIMF
USE YOMSLPHY , ONLY : YRSLPHY
USE YOMCT0   , ONLY : LSLAG, LPC_FULL, LPC_CHEAP, LSLPHY
USE YOMCT3   , ONLY : NSTEP
USE YOMDYN   , ONLY : YRDYN
USE YOMGEM   , ONLY : YRGEM
USE YOMCSGEOM, ONLY : TCSGEOM
USE YOMGSGEOM, ONLY : TGSGEOM
USE YOMOROG  , ONLY : TOROG
USE YOMLUN   , ONLY : NULOUT
USE YOMSC2   , ONLY : NFLDSLB1, NFLDSLB2
USE YOM_YGFL , ONLY : YGFL
USE YOMPHY   , ONLY : LMPHYS, NSORAYFR
USE YOEPHY   , ONLY : LEPHYS, LAGPHY
USE YOMDPHY  , ONLY : YRDPHY
USE YOMMDDH  , ONLY : NDIMSIGMV
USE YOMXFU   , ONLY : LRESET
USE SURFACE_FIELDS_MIX , ONLY : YRSURF
USE YOMGMV   , ONLY : YRGMV
USE EINT_MOD , ONLY : SL_STRUCT
USE YOMLSFORC, ONLY : LMUSCLFA, IMUSCLFA
USE YOMSPSDT , ONLY : YGPSDT
USE YOMTRAJ  , ONLY : TRAJ_TYPE

!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
LOGICAL           ,INTENT(IN)    :: LD_DFISTEP
TYPE(SL_STRUCT),   INTENT(IN)    :: YDSL
LOGICAL           ,INTENT(IN)    :: LDRETCFOU 
LOGICAL           ,INTENT(IN)    :: LDWRTCFOU0 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGPCOMP 
TYPE(TGSGEOM)     ,INTENT(IN)    :: YDGSGEOM(YRDIM%NGPBLKS)
TYPE(TCSGEOM)     ,INTENT(IN)    :: YDCSGEOM(YRDIM%NGPBLKS)
TYPE(TOROG)       ,INTENT(IN)    :: YDOROG(YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLSLP(YRDIM%NPROMA,YRDIMV%NFLEVG,YGFL%NDIMSLP,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSAVTEND(YRDIM%NPROMA,YRDIMV%NFLEVG,YRSLPHY%NVTEND,YRDIM%NGPBLKS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGMVTNDHD_DDH(YRDIM%NPROMA,YRDIMV%NFLEVG,2+YRDIMF%NFTHER,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLTNDHD_DDH(YRDIM%NPROMA,YRDIMV%NFLEVG,1,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGPSDT2D(YRDIM%NPROMA,YGPSDT%NG2D,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV(YRDIM%NPROMA,YRDIMV%NFLEVG,YRGMV%NDIMGMV,YRDIM%NGPBLKS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVS(YRDIM%NPROMA,YRGMV%NDIMGMVS,YRDIM%NGPBLKS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFL(YRDIM%NPROMA,YRDIMV%NFLEVG,YGFL%NDIM,YRDIM%NGPBLKS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLPC(YRDIM%NPROMA,YRDIMV%NFLEVG,YGFL%NDIMPC,YRDIM%NGPBLKS)
REAL(KIND=JPRB),   INTENT(INOUT) :: PGFLPT(YRDIM%NPROMA,YRDIMV%NFLEVG,YGFL%NDIMPT,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSP_SB(YRDIM%NPROMA,YRSURF%YSP_SBD%NLEVS,YRSURF%YSP_SBD%NDIM,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSP_SG(YRDIM%NPROMA,YRSURF%YSP_SGD%NDIM,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSP_RR(YRDIM%NPROMA,YRSURF%YSP_RRD%NDIM,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_VF(YRDIM%NPROMA,YRSURF%YSD_VFD%NDIM,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_VP(YRDIM%NPROMA,YRSURF%YSD_VPD%NDIM,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_VV(YRDIM%NPROMA,YRSURF%YSD_VVD%NDIM,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_VH(YRDIM%NPROMA,YRSURF%YSD_VHD%NDIM,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_VA(YRDIM%NPROMA,YRSURF%YSD_VAD%NDIM,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_VC(YRDIM%NPROMA,YRSURF%YSD_VCD%NDIM,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_VD(YRDIM%NPROMA,YRSURF%YSD_VDD%NDIM,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_SFL(YRDIM%NPROMA,YRSURF%YSD_SFLD%NDIM,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_SFO(YRDIM%NPROMA,YRSURF%YSD_SFOD%NDIM,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_XA(YRDIM%NPROMA,YRSURF%YSD_XAD%NLEVS,YRSURF%YSD_XAD%NDIM,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PEMTD(YRDIM%NPROMA,1:YRDIMV%NFLEVG+1,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PEMTU(YRDIM%NPROMA,1:YRDIMV%NFLEVG+1,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTRSW(YRDIM%NPROMA,1:YRDIMV%NFLEVG+1,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRMOON(YRDIM%NPROMA,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVTNDSI_DDH(YRDIM%NPROMA,YRDIMV%NFLEVG,NDIMSIGMV,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGDEOSI(YRDIM%NPROMM,0:YRDIMV%NFLEVG,2,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGUEOSI(YRDIM%NPROMM,0:YRDIMV%NFLEVG,2,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMU0(YRDIM%NPROMM,NSORAYFR,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMU0_MIN(YRDIM%NPROMM,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMU0_MAX(YRDIM%NPROMM,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGDEOTI(YRDIM%NPROMM,0:YRDIMV%NFLEVG,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGDEOTI2(YRDIM%NPROMM,0:YRDIMV%NFLEVG,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGUEOTI(YRDIM%NPROMM,0:YRDIMV%NFLEVG,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGUEOTI2(YRDIM%NPROMM,0:YRDIMV%NFLEVG,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGEOLT(YRDIM%NPROMM,YRDIMV%NFLEVG,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGEOXT(YRDIM%NPROMM,YRDIMV%NFLEVG,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGRPROX(YRDIM%NPROMM,0:YRDIMV%NFLEVG,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMIXP(YRDIM%NPROMM,0:YRDIMV%NFLEVG,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLUXC(YRDIM%NPROMM,0:YRDIMV%NFLEVG,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGRSURF(YRDIM%NPROMM,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PB1(YDSL%NASLB1,NFLDSLB1)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PB2(YRDIM%NPROMA,NFLDSLB2,YRDIM%NGPBLKS) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGMVT1(YRDIM%NPROMA,YRDIMV%NFLEVG,YRGMV%YT1%NDIM,YRDIM%NGPBLKS) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGMVT1S(YRDIM%NPROMA,YRGMV%YT1%NDIMS,YRDIM%NGPBLKS) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGFLT1(YRDIM%NPROMA,YRDIMV%NFLEVG,YGFL%NDIM1,YRDIM%NGPBLKS) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PEXTRA(YRDIM%NPROMA,YRDIMV%NFLEVG,YRDPHY%NVEXTRDYN,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGMVTNDSL_DDH(YRDIM%NPROMA,YRDIMV%NFLEVG,2+YRDIMF%NFTHER,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGFLTNDSL_DDH(YRDIM%NPROMA,YRDIMV%NFLEVG,YGFL%NUMFLDS,YRDIM%NGPBLKS)
TYPE(TRAJ_TYPE),INTENT(INOUT) :: PTRAJEC

!     ------------------------------------------------------------------

LOGICAL :: LLDIAB, LLFSTEP, LLRESET, LLSLPHY, LLUSEPB1, LLCT, LLCTC, LLCONFX
INTEGER(KIND=JPIM) :: JKGLO, IBL
REAL(KIND=JPRB)    :: ZDT, ZDTPHY, ZTE, ZBETADT
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "cpg.intfb.h"
#include "open_output_lfa.intfb.h"

!     ------------------------------------------------------------------

ASSOCIATE(NTSSG=>YRDPHY%NTSSG, NVCLIS=>YRDPHY%NVCLIS, &
 & NVEXTRDYN=>YRDPHY%NVEXTRDYN, &
 & NFTHER=>YRDIMF%NFTHER, &
 & NPROMNH=>YRDIM%NPROMNH, NPROMVC=>YRDIM%NPROMVC, NPROMDLW=>YRDIM%NPROMDLW, &
 & NPROMDLR=>YRDIM%NPROMDLR, NDGENL=>YRDIM%NDGENL, NPROMA=>YRDIM%NPROMA, &
 & NGPBLKS=>YRDIM%NGPBLKS, NPROMM=>YRDIM%NPROMM, &
 & YT0=>YRGMV%YT0, YT1=>YRGMV%YT1, &
 & NVTEND=>YRSLPHY%NVTEND, &
 & NGPTOT=>YRGEM%NGPTOT, &
 & YSD_VCD=>YRSURF%YSD_VCD, YSP_SBD=>YRSURF%YSP_SBD, YSP_RRD=>YRSURF%YSP_RRD, &
 & YSD_SFOD=>YRSURF%YSD_SFOD, YSD_SFLD=>YRSURF%YSD_SFLD, &
 & YSP_SGD=>YRSURF%YSP_SGD, YSD_VVD=>YRSURF%YSD_VVD, YSD_VPD=>YRSURF%YSD_VPD, &
 & YSD_XAD=>YRSURF%YSD_XAD, YSD_VDD=>YRSURF%YSD_VDD, YSP_RR=>YRSURF%YSP_RR, &
 & YSD_VHD=>YRSURF%YSD_VHD, YSD_VF=>YRSURF%YSD_VF, YSD_VFD=>YRSURF%YSD_VFD, &
 & YSD_VAD=>YRSURF%YSD_VAD, &
 & NFLEVG=>YRDIMV%NFLEVG, NFLEN=>YRDIMV%NFLEN, NFLSA=>YRDIMV%NFLSA, &
 & BETADT=>YRDYN%BETADT, NCURRENT_ITER=>YRDYN%NCURRENT_ITER, TDT=>YRDYN%TDT)
IF (LHOOK) CALL DR_HOOK('CPG_DRV',0,ZHOOK_HANDLE)

IF (LMUSCLFA) CALL OPEN_OUTPUT_LFA

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATION OF SOME SCALARS.
!              -------------------------------------------

LLCT =LPC_FULL.AND.(NCURRENT_ITER > 0)
LLCTC=LPC_CHEAP.AND.(NCURRENT_ITER > 0)
IF(NSTEP > 0) THEN
  LLFSTEP=.FALSE.
ELSE
  LLFSTEP=.TRUE.
ENDIF

! Physics is called in CPG
LLDIAB= (LMPHYS.OR.LEPHYS) .AND. .NOT.LAGPHY .AND. (NCURRENT_ITER == 0)
LLSLPHY = LSLPHY.AND.LSLAG.AND.(.NOT.LLCTC)
! Initial fluxes
IF (CDCONF == 'X') THEN
  LLFSTEP=.TRUE.
ENDIF
LLRESET=LLFSTEP.OR.LRESET

IF (LSLAG .AND. ((NCURRENT_ITER == 0).OR.(LLCT.AND.(.NOT.LLCTC))) ) THEN 
  LLUSEPB1=.TRUE.
ELSE
  LLUSEPB1=.FALSE.
ENDIF

IF (CDCONF == 'A'.OR.CDCONF == 'B') THEN
  ! usual time-step
  ZDT=TDT
  ZDTPHY=TDT
  ZTE=1.0_JPRB
  ZBETADT=BETADT
  LLCONFX=.FALSE.
ELSEIF (CDCONF == 'X') THEN
  ! usual time-step for diagnostics but no SI scheme.
  ZDT=TDT
  ZDTPHY=TDT
  ZTE=1.0_JPRB
  ZBETADT=0.0_JPRB
  LLCONFX=.TRUE.
ELSE
  WRITE(NULOUT,*)'*********ERROR ON CDCONF'
  CALL ABOR1('CPG_DRV: ABOR1 CALLED')
ENDIF

!     ------------------------------------------------------------------

!*       3.    READ BUFFERS, COMPUTE AUXILIARY QUANTITIES.
!              -------------------------------------------

CALL GSTATS(1025,0)

!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE (JKGLO,IBL)

DO JKGLO=1,KGPCOMP,NPROMA

  IBL=(JKGLO-1)/NPROMA+1

  CALL CPG( &
    & LLCONFX,LD_DFISTEP,LDRETCFOU,LDWRTCFOU0,LLFSTEP,LLRESET,LLDIAB,LLSLPHY,LLUSEPB1, &
    & KGPCOMP,JKGLO,YDGSGEOM(IBL),YDCSGEOM(IBL),YDOROG(IBL), & 
    & ZDT,ZDTPHY,ZTE,ZBETADT,YDSL,PGFLSLP(1,1,1,IBL),PSAVTEND(1,1,1,IBL), &
    & PGMVTNDHD_DDH(1,1,1,IBL),PGFLTNDHD_DDH(1,1,1,IBL),PGPSDT2D(1,1,IBL), &
    & PGMV(1,1,1,IBL),PGMVS(1,1,IBL),PGFL(1,1,1,IBL),PGFLPC(1,1,1,IBL),PGFLPT(1,1,1,IBL), &
    & PSP_SB(1,1,1,IBL),PSP_SG(1,1,IBL),PSP_RR(1,1,IBL),PSD_VF(1,1,IBL),PSD_VP(1,1,IBL), &
    & PSD_VV(1,1,IBL),PSD_VH(1,1,IBL),PSD_VA(1,1,IBL),PSD_VC(1,1,IBL),PSD_VD(1,1,IBL), &
    & PSD_SFL(1,1,IBL),PSD_SFO(1,1,IBL),PSD_XA(1,1,1,IBL), &
    & PEMTD(1,1,IBL),PEMTU(1,1,IBL),PTRSW(1,1,IBL),PRMOON(1,IBL),PGMVTNDSI_DDH(1,1,1,IBL), &
    & PGDEOSI(1,0,1,IBL),PGUEOSI(1,0,1,IBL),PGMU0(1,1,IBL),PGMU0_MIN(1,IBL),PGMU0_MAX(1,IBL),&
    & PGDEOTI(1,0,IBL),PGDEOTI2(1,0,IBL),PGUEOTI(1,0,IBL), &
    & PGUEOTI2(1,0,IBL),PGEOLT(1,1,IBL),PGEOXT(1,1,IBL), &
    & PGRPROX(1,0,IBL),PGMIXP(1,0,IBL),PGFLUXC(1,0,IBL),PGRSURF(1,IBL), &
    & PB1,PB2(1,1,IBL),PGMVT1(1,1,1,IBL),PGMVT1S(1,1,IBL),PGFLT1(1,1,1,IBL),PEXTRA(1,1,1,IBL), &
    & PGMVTNDSL_DDH(1,1,1,IBL),PGFLTNDSL_DDH(1,1,1,IBL),PTRAJEC%PHYS(IBL), &
    & PTRAJEC%SLAG(IBL))
  
ENDDO

!$OMP END PARALLEL DO

CALL GSTATS(1025,1)


IF (LMUSCLFA) CALL LFAFER(IMUSCLFA)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CPG_DRV',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE CPG_DRV
