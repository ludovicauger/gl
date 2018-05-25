#ifdef RS6K
@PROCESS NOCHECK
#endif
SUBROUTINE CPG_DRV(YDGEOMETRY,YDGMV,YDSURF,&
 !---------------------------------------------------------------------
 ! - INPUT .
 & CDCONF,LD_DFISTEP,YDGSGEOM,YDCSGEOM,YDOROG,YDSL,LDRETCFOU,LDWRTCFOU0,KGPCOMP, &
 & PGFLSLP,PSAVTEND,PGMVTNDHD_DDH,PGFLTNDHD_DDH,PGPSDT2D, &
 & PFORCEU,PFORCEV,PFORCET,PFORCEQ,&
 !---------------------------------------------------------------------
 ! - INPUT/OUTPUT .
 & PGMV,PGMVS,PGFL,PGFLPC,PGFLPT,&
 & PSP_SB,PSP_SG,PSP_RR,PSP_CL,PSD_VF,PSD_VP,PSD_VV,PSD_VH,PSD_VK,PSD_VA,PSD_VC,&
 & PSD_VD,PSD_SFL,PSD_SFO,PSD_XA,PSD_DI,&
 & PEMTD,PEMTU,PTRSW,PRMOON,PGMVTNDSI_DDH,&
 & PGDEOSI,PGUEOSI,PGMU0,PGMU0_MIN,PGMU0_MAX,&
 & PGDEOTI,PGDEOTI2,PGUEOTI,PGUEOTI2,PGEOLT,PGEOXT,&
 & PGRPROX,PGMIXP,PGFLUXC,PGRSURF,&
 !---------------------------------------------------------------------
 ! - OUTPUT .
 & PB1,PB2,PGMVT1,PGMVT1S,PGFLT1,PEXTRA,&
 & PGMVTNDSL_DDH,PGFLTNDSL_DDH,PTRAJEC,YDDDH)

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
!        PSP_CL       : cls diagnostic quantities fields
!        PSD_VF       : climatological/geographical diagnostic fields
!        PSD_VP       : deep soil diagnostic fields
!        PSD_VV       : vegetation diagnostic fields
!        PSD_VH       : convective cloud diagnostic fields
!        PSD_VK       : convective cloud prognostic fields
!        PSD_VA       : aerosol diagnostic fields
!        PSD_VC       : climatological ozone profiles diagnostic fields
!        PSD_VD       : diagnostic fields
!        PSD_SFL      : SFLUX diagnostic fields
!        PSD_SFO      : SFORC diagonstic fields
!        PSD_PF       : precip fraction 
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
!        YDDDH        : diagnostic superstructure

!     OUTPUT:
!     -------
!        PB1          : "SLBUF1" buffer for interpolations in SL scheme.
!        PB2          : "SLBUF2" buffer.
!        PGMVT1       : upper air GMV variables buffer.
!        PGMVT1S      : surface GMV variables buffer.
!        PGFLT1       : GFL variables buffer.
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
!   2013-11, J. Masek: Passing intermittency arrays for ACRANEB2.
!      F. Vana  28-Nov-2013 : Redesigned trajectory handling.
!      M. Diamantakis Dec 13 Add code for LSETTLSVF=T option
!      M. Ahlgrimm Apr 2014: Add lake variables and precip fraction to DDH oon to DDH output
!     K. Yessad (July 2014): Move some variables.
!     2017-12, J. Masek: Shifted dimensioning of PGMU0.
! End Modifications
!-------------------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE YOMGMV   , ONLY : TGMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIMF  , ONLY : YRDIMF
USE YOMSLPHY , ONLY : YRSLPHY
USE YOMCT0   , ONLY : LSLAG, LSLPHY
USE YOMDYNA  , ONLY : LPC_FULL, LPC_CHEAP
USE YOMCT3   , ONLY : NSTEP
USE YOMRIP   , ONLY : YRRIP
USE YOMDYN   , ONLY : YRDYN
USE YOMOROG  , ONLY : TOROG
USE YOMLUN   , ONLY : NULOUT
USE YOM_YGFL , ONLY : YGFL
USE YOMPHY   , ONLY : YRPHY
USE YOEPHY   , ONLY : YREPHY
USE YOMDPHY  , ONLY : YRDPHY
USE YOMMDDH  , ONLY : YRMDDH
USE YOMXFU   , ONLY : YRXFU
USE EINT_MOD , ONLY : SL_STRUCT
USE YOMLSFORC, ONLY : LMUSCLFA, NMUSCLFA
USE YOMSPSDT , ONLY : YGPSDT
USE YOMTRAJ  , ONLY : TRAJ_TYPE
USE MPL_MODULE ,ONLY: MPL_ALLREDUCE
USE YOMMP0   , ONLY : MYPROC, NPROC
USE PTRSLB1  , ONLY : YRPTRSLB1
USE PTRSLB2  , ONLY : YRPTRSLB2
USE DDH_MIX  , ONLY : TYP_DDH
!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)    :: YDGEOMETRY
TYPE(TGMV) ,    INTENT(INOUT)    :: YDGMV
TYPE(TSURF),    INTENT(INOUT)    :: YDSURF
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
LOGICAL           ,INTENT(IN)    :: LD_DFISTEP
TYPE(SL_STRUCT),   INTENT(IN)    :: YDSL
LOGICAL           ,INTENT(IN)    :: LDRETCFOU 
LOGICAL           ,INTENT(IN)    :: LDWRTCFOU0 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGPCOMP 
TYPE(TGSGEOM)     ,INTENT(IN)    :: YDGSGEOM(NGPBLKS)
TYPE(TCSGEOM)     ,INTENT(IN)    :: YDCSGEOM(NGPBLKS)
TYPE(TOROG)       ,INTENT(IN)    :: YDOROG(NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLSLP(NPROMA,NFLEVG,YGFL%NDIMSLP,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSAVTEND(NPROMA,NFLEVG,NVTEND,NGPBLKS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGMVTNDHD_DDH(NPROMA,NFLEVG,2+NFTHER,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLTNDHD_DDH(NPROMA,NFLEVG,1,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGPSDT2D(NPROMA,YGPSDT%NG2D,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFORCEU(NPROMA,NFLEVG,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFORCEV(NPROMA,NFLEVG,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFORCET(NPROMA,NFLEVG,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFORCEQ(NPROMA,NFLEVG,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV(NPROMA,NFLEVG,NDIMGMV,NGPBLKS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVS(NPROMA,NDIMGMVS,NGPBLKS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFL(NPROMA,NFLEVG,YGFL%NDIM,NGPBLKS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLPC(NPROMA,NFLEVG,YGFL%NDIMPC,NGPBLKS)
REAL(KIND=JPRB),   INTENT(INOUT) :: PGFLPT(NPROMA,NFLEVG,YGFL%NDIMPT,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSP_SB(NPROMA,YSP_SBD%NLEVS,YSP_SBD%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSP_SG(NPROMA,YSP_SGD%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSP_RR(NPROMA,YSP_RRD%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_VF(NPROMA,YSD_VFD%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_VP(NPROMA,YSD_VPD%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_VV(NPROMA,YSD_VVD%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_VH(NPROMA,YSD_VHD%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_VA(NPROMA,YSD_VAD%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_VC(NPROMA,YSD_VCD%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_VD(NPROMA,YSD_VDD%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_SFL(NPROMA,YSD_SFLD%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_SFO(NPROMA,YSD_SFOD%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_XA(NPROMA,YSD_XAD%NLEVS,YSD_XAD%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PEMTD(NPROMA,1:NFLEVG+1,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PEMTU(NPROMA,1:NFLEVG+1,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTRSW(NPROMA,1:NFLEVG+1,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRMOON(NPROMA,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVTNDSI_DDH(NPROMA,NFLEVG,NDIMSIGMV,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGDEOSI(NPROMM,0:NFLEVG,2,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGUEOSI(NPROMM,0:NFLEVG,2,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMU0(NPROMM,NSORAYFR,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMU0_MIN(NPROMM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMU0_MAX(NPROMM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGDEOTI(NPROMM,0:NFLEVG,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGDEOTI2(NPROMM,0:NFLEVG,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGUEOTI(NPROMM,0:NFLEVG,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGUEOTI2(NPROMM,0:NFLEVG,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGEOLT(NPROMM,NFLEVG,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGEOXT(NPROMM,NFLEVG,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGRPROX(NPROMM,0:NFLEVG,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMIXP(NPROMM,0:NFLEVG,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLUXC(NPROMM,0:NFLEVG,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGRSURF(NPROMM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PB1(YDSL%NASLB1,NFLDSLB1)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PB2(NPROMA,NFLDSLB2,NGPBLKS) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGMVT1(NPROMA,NFLEVG,YT1%NDIM,NGPBLKS) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGMVT1S(NPROMA,YT1%NDIMS,NGPBLKS) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGFLT1(NPROMA,NFLEVG,YGFL%NDIM1,NGPBLKS) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PEXTRA(NPROMA,NFLEVG,NVEXTRDYN,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGMVTNDSL_DDH(NPROMA,NFLEVG,2+NFTHER,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGFLTNDSL_DDH(NPROMA,NFLEVG,YGFL%NUMFLDS,NGPBLKS)

!     ------------------------------------------------------------------
LOGICAL :: LLDIAB, LLFSTEP, LLRESET, LLSLPHY, LLUSEPB1, LLCT, LLCTC, LLCONFX
INTEGER(KIND=JPIM) :: JKGLO, IBL, JLEV
INTEGER(KIND=JPIM) :: ISETTLOFF(YDGEOMETRY%YRDIMV%NFLEVG)
INTEGER(KIND=JPIM) :: IWSETTLOFF(YDGEOMETRY%YRDIMV%NFLEVG,YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB)    :: ZDT, ZDTPHY, ZTE, ZBETADT
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "cpg.intfb.h"
#include "open_output_lfa.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPG_DRV',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NDIM=>YGFL%NDIM, NDIM1=>YGFL%NDIM1, NDIMPC=>YGFL%NDIMPC, &
 & NDIMPT=>YGFL%NDIMPT, NDIMSLP=>YGFL%NDIMSLP, NUMFLDS=>YGFL%NUMFLDS, &
 & NDGENL=>YDDIM%NDGENL, NGPBLKS=>YDDIM%NGPBLKS, NPROMA=>YDDIM%NPROMA, &
 & NPROMDLR=>YDDIM%NPROMDLR, NPROMDLW=>YDDIM%NPROMDLW, NPROMM=>YDDIM%NPROMM, &
 & NPROMNH=>YDDIM%NPROMNH, NPROMVC=>YDDIM%NPROMVC, &
 & NFTHER=>YRDIMF%NFTHER, &
 & NFLEN=>YDDIMV%NFLEN, NFLEVG=>YDDIMV%NFLEVG, NFLSA=>YDDIMV%NFLSA, &
 & NTSSG=>YRDPHY%NTSSG, NVCLIS=>YRDPHY%NVCLIS, NVEXTRDYN=>YRDPHY%NVEXTRDYN, &
 & BETADT=>YRDYN%BETADT, LSETFSTAT=>YRDYN%LSETFSTAT, LSETTLSVF=>YRDYN%LSETTLSVF, &
 & NCURRENT_ITER=>YRDYN%NCURRENT_ITER, NFLEVSF=>YRDYN%NFLEVSF, &
 & LAGPHY=>YREPHY%LAGPHY, LEPHYS=>YREPHY%LEPHYS, &
 & NGPTOTG=>YDGEM%NGPTOTG, &
 & NDIMGMV=>YDGMV%NDIMGMV, NDIMGMVS=>YDGMV%NDIMGMVS, YT0=>YDGMV%YT0, &
 & YT1=>YDGMV%YT1, &
 & NDIMSIGMV=>YRMDDH%NDIMSIGMV, &
 & NFLDSLB1=>YRPTRSLB1%NFLDSLB1, &
 & NFLDSLB2=>YRPTRSLB2%NFLDSLB2, &
 & NSTART=>YRRIP%NSTART, TDT=>YRRIP%TDT, &
 & NVTEND=>YRSLPHY%NVTEND, &
 & YSD_PFD=>YDSURF%YSD_PFD, YSD_SFLD=>YDSURF%YSD_SFLD, &
 & YSD_SFOD=>YDSURF%YSD_SFOD, YSD_VAD=>YDSURF%YSD_VAD, YSD_VCD=>YDSURF%YSD_VCD, &
 & YSD_VDD=>YDSURF%YSD_VDD, YSD_VF=>YDSURF%YSD_VF, YSD_VFD=>YDSURF%YSD_VFD, &
 & YSD_VHD=>YDSURF%YSD_VHD, YSD_VKD=>YDSURF%YSD_VKD, YSD_VPD=>YDSURF%YSD_VPD,&
 & YSD_VVD=>YDSURF%YSD_VVD, &
 & YSD_XAD=>YDSURF%YSD_XAD, YSP_RR=>YDSURF%YSP_RR, YSP_RRD=>YDSURF%YSP_RRD, &
 & YSP_CL=>YDSURF%YSP_CL, YSP_CLD=>YDSURF%YSP_CLD, &
 & YSP_SBD=>YDSURF%YSP_SBD, YSP_SGD=>YDSURF%YSP_SGD, &
 & LRESET=>YRXFU%LRESET, &
 & NSORAYFR=>YRPHY%NSORAYFR, LMPHYS=>YRPHY%LMPHYS)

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

!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE (JKGLO,IBL) &
!$OMP&  FIRSTPRIVATE(YDDDH) LASTPRIVATE(YDDDH)
DO JKGLO=1,KGPCOMP,NPROMA

  IBL=(JKGLO-1)/NPROMA+1

  CALL CPG( &
    & LLCONFX,LD_DFISTEP,LDRETCFOU,LDWRTCFOU0,LLFSTEP,LLRESET,LLDIAB,LLSLPHY,LLUSEPB1, &
    & KGPCOMP,JKGLO,YDGSGEOM(IBL),YDCSGEOM(IBL),YDOROG(IBL), & 
    & ZDT,ZDTPHY,ZTE,ZBETADT,YDSL,PGFLSLP(1,1,1,IBL),PSAVTEND(1,1,1,IBL), &
    & PGMVTNDHD_DDH(1,1,1,IBL),PGFLTNDHD_DDH(1,1,1,IBL),PGPSDT2D(1,1,IBL), &
    & PFORCEU(1,1,IBL),PFORCEV(1,1,IBL),PFORCET(1,1,IBL),PFORCEQ(1,1,IBL),&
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
    & PGMVTNDSL_DDH(1,1,1,IBL),PGFLTNDSL_DDH(1,1,1,IBL))
  
ENDDO

!$OMP END PARALLEL DO

CALL GSTATS(1025,1)

IF (LSETTLSVF.AND.NSTEP>NSTART.AND.LSETFSTAT) THEN
  ISETTLOFF=0
  DO JLEV=1,NFLEVSF
    DO IBL=1,NGPBLKS
      ISETTLOFF(JLEV)=ISETTLOFF(JLEV)+IWSETTLOFF(JLEV,IBL)
    ENDDO
  ENDDO
 
  IF (NPROC>1) THEN
    CALL MPL_ALLREDUCE( ISETTLOFF,'SUM',LDREPROD=.FALSE.,CDSTRING='CPG_DRV:')
  ENDIF

  IF (MYPROC == 1) THEN
    DO JLEV=1,NFLEVSF
      WRITE(NULOUT,*) '% of pts extrapolation is off at lev:',JLEV,'is:',100.*ISETTLOFF(JLEV)/NGPTOTG
    ENDDO
  ENDIF
ENDIF


IF (LMUSCLFA) CALL LFAFER(NMUSCLFA)

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CPG_DRV',1,ZHOOK_HANDLE)
END SUBROUTINE CPG_DRV
