#ifdef RS6K
@PROCESS NOCHECK
#endif
SUBROUTINE CPG_GP(YDGEOMETRY,YDGMV,YDSURF,&
 !---------------------------------------------------------------------
 ! - INPUT .
 & LD_DFISTEP,KST,KEND,KSTC,KENDC,KBL,KSTGLO,LDLFSTEP,LDLDIAB,PDT,PTE,&
 & KIBL,&
 !---------------------------------------------------------------------
 ! - INPUT/OUTPUT .
 & PGFL,PGMV,PGMVS,&
 & PSP_RR,PSP_SB,PSP_SG,PSD_VF,PSD_VV,&
 & PGMVTNDSL,PGFLTNDSL,&
 !---------------------------------------------------------------------
 ! - OUTPUT .
 & POROGL,POROGM,&
 & PRE0,PRE0L,PRE0M,PRE0F,PNHPRE0F,PNHPRE0H,PXYB0,PUVH0,&
 & PHI0,PHIF0,PHI0FL,PHI0FM,&
 & PRCP0,PCTY0,PGWFT0,PKENE0,PRT0L,PRT0M,&
 & PVCRS0,PVCW0F,PWDLW0F,PRDLR0,PRDLR9,&
 & PRE9,PRE9F,PNHPRE9F,PNHPRE9H,PXYB9,&
 & PHI9,PHIF9,PRCP9,PGWFT9,PVCRSSA9F,&
 & PGPAR,PB2,&
 & PGMVT1,PGMVT1S,PGFLT1,&
 & PKOZO,PQS,PQICE,PQLI,PQRAIN,PQSNOW,&
 & PATND,PDBBC,PRDPHI,PGWT0,PGWT9,PGWS,PGWFL,PGWFM,&
 & PNHXT0,PNHXT9,PQCHA0L,PQCHA0M,PEXTRA,YDDDH)

!**** *CPG_GP* - Grid point calculations:
!                initial part of not lagged grid-point calculations.

!     Purpose.
!     --------
!           Grid point calculations:
!           initial part of not lagged grid-point calculations.
!           - get data in buffers.
!           - multiply p-order horizontal derivatives by M**p.
!           - second part of the temporal filter.
!           - grid-point calculations for nudging.
!           - grid-point calculations for NSPONGE > 0
!           - calls some GP... routines to initialise some auxiliary variables.
!           - sets-up and PB2.

!           Abbreviation "vwv" stands for "vertical wind variable".

!           Most comments stand for thin layer equations.
!           For deep-layer equations:
!           * "grad" is the semi-reduced gradient (grad=(r/a)geograd).
!           * if LRWSDLR=T, hydrostatic pressure quantities are now based on
!             "presim" instead of "prehyd", where d(presim)/d(prehyd)=(r**2/a**2)*(G/g)

!**   Interface.
!     ----------
!        *CALL* *CPG_GP(...)*

!        Explicit arguments :
!        --------------------

!     INPUT:
!     ------
!        LD_DFISTEP   : 'D' -> DFI computations
!        KST       : first element of work.
!        KEND      : last element of work.
!        KSTC,KENDC: the same as KST,KEND but including zone C for ALADIN.
!        KBL       : block number.
!        KSTGLO    : global offset.
!        LDLFSTEP  : .T.: first time-step?
!        LDLDIAB   : .T. if complete physics is activated and predictor step.
!        PDT       : For a leap-frog scheme (three time level scheme):
!                     'dt' at the first time-step, '2 dt' otherwise.
!                    For a 2TL SL scheme: timestep 'dt'.
!        PTE       : 1. or 0. according to different configurations.
!        KIBL      : index into YRGSGEOM/YRCSGEOM types in YDGEOMETRY 

!     INPUT/OUTPUT:
!     -------------
!        PGFL      : unified_treatment grid-point fields at t
!        PGMV      : upper air GMV variables at time t and t-dt.
!        PGMVS     : surface GMV variables at time t and t-dt.
!        PSP_RR    : surface prognostic quantities
!        PSP_SB    : soil prognostic quantities for the different reservoirs
!        PSP_SG    : surface snow prognostic quantities
!        PSD_VF    : climatological/geographical diagnostic fields
!        PSD_VV    : vegetation diagnostic fields
!        PGMVTNDSL : GMV(t+dt,F)-GMV(t or t-dt,O) for DDH
!        PGFLTNDSL : GFL(t+dt,F)-GFL(t or t-dt,O) for DDH

!     OUTPUT:
!     -------
!        POROGL    : zonal component of "grad(surf orography)"
!        POROGM    : meridian component of "grad(surf orography)"
!        PRE0      : hydrostatic pressure "prehyd" at half levels at time t.
!        PRE0L     : zonal component of "grad prehyds" at t.
!        PRE0M     : meridian component of "grad prehyds" at t.
!        PRE0F     : hydrostatic pressure "prehyd" at full levels at time t.
!        PNHPRE0F  : "pre" at full levels (time t).
!        PNHPRE0H  : "pre" at half levels (time t).
!        PXYB0     : contains pressure depth, "delta", "alpha" at t.
!        PUVH0     : horizontal wind at time t at half levels.
!        PHI0      : geopotential height "gz" at t at half levels.
!        PHIF0     : geopotential height "gz" at t at full levels.
!        PHI0FL    : zonal component of "grad (gz)" at t at full levels.
!        PHI0FM    : meridian component of "grad (gz)" at t at full levels.
!        PRCP0     : contains "cp", "R" and "Kap=R/Cp" at t.
!        PCTY0     : contains vertical velocities, vertical integral of divergence at t.
!        PGWFT0    : [Gw] at full layers at t.
!        PKENE0    : kinetic energy at t.
!        PRT0L     : zonal component of "grad RT" at full levels.
!        PRT0M     : meridian component of "grad RT" at full levels.
!        PVCRS0    : array containing quantities for LVERCOR=T (for ex. rs/a) at t.
!        PVCW0F    : pseudo-vertical velocity " W = Drs/Dt " at full levels at t.
!        PWDLW0F   : vertical velocity " w = Dr/Dt " at full levels at t.
!        PRDLR0    : array containing "r/a", "a/r", "grad(r/a)" at t.
!        PRDLR9    : array containing "r/a", "a/r" at t-dt.
!        PRE9      : hydrostatic pressure "prehyd" at half levels at t-dt.
!        PRE9F     : hydrostatic pressure "prehyd" at full levels at time t-dt.
!        PNHPRE9F  : "pre" at full levels (time t-dt).
!        PNHPRE9H  : "pre" at half levels (time t-dt).
!        PXYB9     : contains pressure depth, "delta", "alpha" at t-dt.
!        PHI9      : geopotential height "gz" at t-dt at half levels.
!        PHIF9     : geopotential height "gz" at t-dt at full levels.
!        PRCP9     : contains "cp", "R" and "Kap=R/Cp" at t-dt.
!        PGWFT9    : [Gw] at full levels at t-dt.
!        PVCRSSA9F : "rs/a" at full levels at t-dt.
!        PGPAR     : surface fields for AROME.
!        PB2       : "SLB2" buffer.
!        PGMVT1    : upper air GMV variables at t+dt.
!        PGMVT1S   : surface GMV variables at t+dt.
!        PGFLT1    : GFL variables at t+dt.
!        PKOZO     : fields for photochemistery of ozon.
!        PQS       : specific humidity at surface level.
!        PQICE     : specific humidity of solid water for radiation.
!        PQLI      : specific humidity of liquid water for radiation.
!        PQRAIN    : specific humidity of rain for radiation.
!        PQSNOW    : specific humidity of snow for radiation.
!        PATND     : adiabatic Lagrangian tendencies.
!        PDBBC     : [D (r**2/a**2) (Gw)_surf / Dt]_adiab if lrwsdlr.and.lrwsdlr2=T.
!                    [D (Gw)_surf / Dt]_adiab otherwise.
!        PRDPHI    : pre/(Rd T prehyd [Delta log(prehyd)]) at t.
!        PGWT0     : [Gw] at t (LGWADV=T only).
!        PGWT9     : [Gw] at t-dt (LGWADV=T only).
!                    for PGWT0 and PGWT9:
!                    * half level 0 to nflevg-1 values if LVFE_GW=F.
!                    * full level 1 to nflevg values if LVFE_GW=T.
!        PGWS      : (r**2/a**2)_surf [Gw]_surf at t if lrwsdlr.and.lrwsdlr2=T
!                    [Gw]_surf at t otherwise (LRDBBC only).
!        PGWFL     : zonal comp grad(Gw) at full level at t.
!        PGWFM     : meridian comp grad(Gw) at full level at t.
!        PNHXT0    : term 'NHX' at t.
!        PNHXT9    : term 'NHX' at t-dt.
!        PQCHA0L   : zonal comp grad(log(pre/prehyd)).
!        PQCHA0M   : merid comp grad(log(pre/prehyd)).
!        PEXTRA    : additional quantity for diagnostics.
!        YDDDH     : diagnostic superstructure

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
!        K. YESSAD, after parts 1, 2 and 3 of old CPG. 

! Modifications
! -------------
!   Original : 01-08-16
!   04 JAN 2002: K.YESSAD - pruning; thin layer hyp relaxation for SL.
!   03-2002      J.Vivoda : - nonlinear model calculation organized according time
!                           - PC schemes for NH dynamics (LPC_XXXX keys)
!   02-04-22 : C. Fischer - add call to wrnhtrajm (moved from mf_phys)
!   02-09-18 : C. Moussy  - add call gptenc (1.1) 
!   02-07-09 : C. Fischer - add cdlock values to calls (gphluv,gphlwi,gnhgrp)
!   02-09-30 : P. Smolikova - variable d4 in NH
!   12-10-2002, J. Masek  - phasing of PC bugfix
!                         - introducing new sponge (modified interface
!                           to GPSPNG, LEPONGE replaced by NSPONGE)
!   Modified 08-2002 C. Smith : use "w" as prognostic variable in the
!    semi-lag advection of vertical divergence in the NH model.
!   03-01-31 : P. Smolikova - variable d4 in 2tl PC NH
!   Modified 2003-07-17 C. Fischer - psvdauxt0* come from pgmv
!   03-05-01 : P. Termonia - change argument in call gptenc KEND -> KENDC
!   01-Oct-2003 M. Hamrud  CY28 Cleaning
!   10-Jan-2004 M. Hamrud  CY28R1 Cleaning
!   Jan-2004 K. YESSAD  split GP_SPV into GP_SPV + GPMPFC_GMVS;
!               remove PZSPT.. array and use PGMVS instead.
!   03-Jun-2004 J. Masek  NH cleaning (NPDVAR, LFULLIMP, LPC_NOTR)
!   01-Jul-2004 K. Yessad  Make clearer the tests for PC scheme.
!   20-Feb-2005 J. Vivoda  3TL PC Eulerian scheme, GWADV scheme for PC_FULL 
!   14-Nov-2004 Y. Seity : new arguments to GPRCP and GPSPNG 
!       (rain, snow and graupel),read surface fields for AROME
!       (via PGPAR and GPARBUF)
!   06-Jan-2005 K. Yessad: clearer rewriting of the NH model.
!   15-Jan-2006 M.Hamrud  Revised GPRCP
!   25-Jan-2006 F. Bouyssel: add security on YS if LPROCLD
!   01-Jul-2006 M.Hamrud : Revised surface fields
!   06-Mar-2006 R. Zaaboul Add LMSE when reading PGPAR for Arome
!   06-Jun-2006 S. Malardel: add vertical velocity forcing (CALL GPCTY_FORC)
!   26-Oct-2006 A. Alias : Change in UPDSST arguments list
!   17-Apr-2007 S.Ivatek-S: Over dimensioning of PGPAR to NGPAR+1 and PGPNH to
!                NFGPNH+1, boundary checking problem if NGPAR=0 or NFGPNH=0 bf
!   J. Vivoda and K. Yessad (Oct 2007): VFE for NH model. 
!   N. Wedi and K. Yessad (Nov 2007): ND4SYS=2 to stabilize NH model.
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!   K. Yessad (Sep 2008): prune enhanced diffusion (lfrein).
!   F. Bouyssel (Nov 2008): Removal of LPROCLD protection
!   K. Yessad Nov 2008: rationalisation of dummy argument interfaces
!   K. Yessad (Dec 2008): remove dummy CDLOCK
!   K. Yessad (March 2009): correct false comments for LRWSDLG=T
!   K. Yessad (Aug 2009): remove LPC_OLD in TL and AD codes.
!   K. Yessad (Nov 2009): cleanings, DT/Dt now pre-computed in CPG_GP.
!   K. Yessad (Nov 2009): prune lpc_old.
!   K. Yessad (Dec 2009): LRWSDLW,LRWSDLR,LRWSDLG=T,T,T in NH model for LGWADV=F.
!   A. Alias  (Mar 2011) No nudging of SST when LSME=.T.
!   K. Yessad (Nov 2011): various contributions.
!   N. Wedi   (Nov 2011): add LGRADSP
!   M. Ahlgrimm  31-Oct-2011 add rain, snow and PEXTRA to DDH output
!   K. Yessad (Nov 2012): simplify testings.
!   T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!   P. Smolikova and J. Vivoda (Oct 2013): new options for VFE-NH
!   K. Yessad (July 2014): Move some variables.
! End Modifications
!     ------------------------------------------------------------------

USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE SURFACE_FIELDS_MIX , ONLY : TSURF, GPPOPER
USE YOMGMV   , ONLY : TGMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIMF  , ONLY : YRDIMF
USE YOMCT0   , ONLY : LSLAG, LTWOTL, LSPRT, LNHDYN, LRPLANE, LSFORC
USE YOMCT3   , ONLY : NSTEP
USE YOMCST   , ONLY : RD, RV, RG
USE YOMDYN   , ONLY : YRDYN
USE YOMDYNA  , ONLY : NPDVAR, NVDVAR, LGWADV, LRDBBC, ND4SYS, LPC_FULL,&
 & LNH_PDVD, LNH_GEOGW, LVERCOR, LRWSDLW, LRWSDLR, LRWSDLR2, LNHX, L3DTURB, LGRADSP, LRUBC
USE YOMGPPB  , ONLY : GPARBUF
USE YOM_YGFL , ONLY : YGFL
USE YOMNUD   , ONLY : NFNUDG, LNUDG
USE YOMSNU   , ONLY : XPNUDG
USE YOMIOPNH , ONLY : LTRAJNH, NG3NH95 
USE YOMSIMPHL, ONLY : YRSIMPHL
USE YOEPHY   , ONLY : YREPHY
USE YOPHLC   , ONLY : YRPHLC
USE YOMDPHY  , ONLY : YRDPHY
USE YOMCVER  , ONLY : LVERTFE, LVFE_X_TERM, LVFE_Z_TERM, LVFE_GW
USE YOMPONG  , ONLY : NSPONGE
USE PTRSLB2  , ONLY : YRPTRSLB2
USE YOMARPHY , ONLY : YRARPHY
USE YOMPARAR , ONLY : YRPARAR
USE YOMLSFORC, ONLY : LSW_FRC, LSOMEGA_FRC
USE YOMGWDIAG, ONLY : UPDATE_GWDIAG,LGWDIAGS_ON
USE PAR_RDLR , ONLY : JP_ASRF, JP_ASRH, JP_DIMR0, JP_DIMR9
USE YOMLDDH  , ONLY : YRLDDH
USE YOMMDDH  , ONLY : YRMDDH
USE INTDYN_MOD,ONLY : YYTVC0, YYTVC, YYTTND, YYTHW0, YYTHW9,&
 & YYTCTY0, YYTXYBDER0, YYTRCP0, YYTRCP9, YYTXYB0, YYTXYB9
USE ELBC0A_MOD,ONLY : LTENC
USE SPNG_MOD , ONLY : YRSPNG
USE DDH_MIX, ONLY   : TYP_DDH

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
TYPE(TGMV)        ,INTENT(INOUT) :: YDGMV
TYPE(TSURF)       ,INTENT(INOUT) :: YDSURF
LOGICAL           ,INTENT(IN)    :: LD_DFISTEP
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTC 
INTEGER(KIND=JPIM),INTENT(IN)    :: KENDC 
INTEGER(KIND=JPIM),INTENT(IN)    :: KBL 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTGLO 
LOGICAL           ,INTENT(IN)    :: LDLFSTEP 
LOGICAL           ,INTENT(IN)    :: LDLDIAB 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDT
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTE 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIBL
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFL(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YGFL%NDIM) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDGMV%NDIMGMV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVS(YDGEOMETRY%YRDIM%NPROMA,YDGMV%NDIMGMVS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSP_RR(YDGEOMETRY%YRDIM%NPROMA,YDSURF%YSP_RRD%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSP_SB(YDGEOMETRY%YRDIM%NPROMA,YDSURF%YSP_SBD%NLEVS,YDSURF%YSP_SBD%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSP_SG(YDGEOMETRY%YRDIM%NPROMA,YDSURF%YSP_SGD%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_VF(YDGEOMETRY%YRDIM%NPROMA,YDSURF%YSD_VFD%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_VV(YDGEOMETRY%YRDIM%NPROMA,YDSURF%YSD_VVD%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVTNDSL(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,2+YRDIMF%NFTHER)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLTNDSL(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YGFL%NUMFLDS) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: POROGL(YDGEOMETRY%YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: POROGM(YDGEOMETRY%YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRE0(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRE0L(YDGEOMETRY%YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRE0M(YDGEOMETRY%YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRE0F(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PNHPRE0F(YDGEOMETRY%YRDIM%NPROMNH,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PNHPRE0H(YDGEOMETRY%YRDIM%NPROMNH,0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PXYB0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTXYB0%NDIM) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUVH0(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG,YYTHW0%NDIM) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PHI0(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PHIF0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PHI0FL(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PHI0FM(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRCP0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTRCP0%NDIM)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCTY0(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG,YYTCTY0%NDIM) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGWFT0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PKENE0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRT0L(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRT0M(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVCRS0(YDGEOMETRY%YRDIM%NPROMVC,0:YDGEOMETRY%YRDIMV%NFLEVG,YYTVC0%NDIM) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVCW0F(YDGEOMETRY%YRDIM%NPROMVC,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PWDLW0F(YDGEOMETRY%YRDIM%NPROMDLW,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRDLR0(YDGEOMETRY%YRDIM%NPROMDLR,0:YDGEOMETRY%YRDIMV%NFLEVG,JP_DIMR0) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRDLR9(YDGEOMETRY%YRDIM%NPROMDLR,0:YDGEOMETRY%YRDIMV%NFLEVG,JP_DIMR9) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRE9(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRE9F(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PNHPRE9F(YDGEOMETRY%YRDIM%NPROMNH,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PNHPRE9H(YDGEOMETRY%YRDIM%NPROMNH,0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PXYB9(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTXYB9%NDIM) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PHI9(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PHIF9(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRCP9(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTRCP9%NDIM)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGWFT9(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVCRSSA9F(YDGEOMETRY%YRDIM%NPROMVC,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGPAR(YDGEOMETRY%YRDIM%NPROMA,YRPARAR%NGPAR+1)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PB2(YDGEOMETRY%YRDIM%NPROMA,YRPTRSLB2%NFLDSLB2) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGMVT1(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDGMV%YT1%NDIM) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGMVT1S(YDGEOMETRY%YRDIM%NPROMA,YDGMV%YT1%NDIMS) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGFLT1(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YGFL%NDIM1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PKOZO(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG*YRDPHY%NVCLIS+1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQS(YDGEOMETRY%YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQICE(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQLI(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQRAIN(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQSNOW(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PATND(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTTND%NDIM)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDBBC(YDGEOMETRY%YRDIM%NPROMNH)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRDPHI(YDGEOMETRY%YRDIM%NPROMNH,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGWT0(YDGEOMETRY%YRDIM%NPROMNH,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGWT9(YDGEOMETRY%YRDIM%NPROMNH,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGWS(YDGEOMETRY%YRDIM%NPROMNH)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGWFL(YDGEOMETRY%YRDIM%NPROMNH,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGWFM(YDGEOMETRY%YRDIM%NPROMNH,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PNHXT0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PNHXT9(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQCHA0L(YDGEOMETRY%YRDIM%NPROMNH,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQCHA0M(YDGEOMETRY%YRDIM%NPROMNH,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PEXTRA(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YRDPHY%NVEXTRDYN)
TYPE(TYP_DDH)     ,INTENT(INOUT) :: YDDDH
!     ------------------------------------------------------------------
INTEGER(KIND=JPIM) :: IFLAG, INHFIELDS
INTEGER(KIND=JPIM) :: JLEV, JROF, JGFL
LOGICAL :: LLSTR
LOGICAL :: LLDER
LOGICAL :: LLGWF0,LLGWF9,LLGDWI
LOGICAL :: LLGPXX

!     ==== SPECIFIC "LVERCOR=T" QUANTITIES ===
!     ==== COMPUTED IN GPVC... ROUTINES ======
REAL(KIND=JPRB) :: ZVCMUS0F(YDGEOMETRY%YRDIM%NPROMVC,YDGEOMETRY%YRDIMV%NFLEVG)  ! "mu_s" at full levels
REAL(KIND=JPRB) :: ZVCMUS0FL(YDGEOMETRY%YRDIM%NPROMVC,YDGEOMETRY%YRDIMV%NFLEVG) ! zonal comp of "grad mu_s" at full levels
REAL(KIND=JPRB) :: ZVCMUS0FM(YDGEOMETRY%YRDIM%NPROMVC,YDGEOMETRY%YRDIMV%NFLEVG) ! merid comp of "grad mu_s" at full levels
REAL(KIND=JPRB) :: ZVCTS0F(YDGEOMETRY%YRDIM%NPROMVC,YDGEOMETRY%YRDIMV%NFLEVG,3) ! "Ts" and derivatives at full levels
REAL(KIND=JPRB) :: ZVCRS9(YDGEOMETRY%YRDIM%NPROMVC,0:YDGEOMETRY%YRDIMV%NFLEVG,YYTVC%NDIM) ! cf. PVCRS0 but at t-dt.

!    ==== MISCELLANEOUS ======================
REAL(KIND=JPRB) :: ZXYBDER0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTXYBDER0%NDIM) ! cf. PXYBDER in GPGRXYB (time t).
REAL(KIND=JPRB) :: ZNHPRE0L(YDGEOMETRY%YRDIM%NPROMNH,YDGEOMETRY%YRDIMV%NFLEVG)  ! zon comp of "grad pre" at full levels (t)
REAL(KIND=JPRB) :: ZNHPRE0M(YDGEOMETRY%YRDIM%NPROMNH,YDGEOMETRY%YRDIMV%NFLEVG)  ! mer comp of "grad pre" at full levels (t)
REAL(KIND=JPRB) :: ZRNHPPI0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)   ! "prehyd/pre" at full levels (time t).
REAL(KIND=JPRB) :: ZRNHPPI9(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)   ! "prehyd/pre" at full levels (t-dt).
REAL(KIND=JPRB) :: ZPRE9L(YDGEOMETRY%YRDIM%NPROMA)            ! zonal comp of "grad prehyds" at t-dt
REAL(KIND=JPRB) :: ZPRE9M(YDGEOMETRY%YRDIM%NPROMA)            ! merid comp of "grad prehyds" at t-dt
REAL(KIND=JPRB) :: ZRPRE0F(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)    ! cf. PRPREF in GPCTY (time t).
REAL(KIND=JPRB) :: ZRRED9(YDGEOMETRY%YRDIM%NPROMNH,YDGEOMETRY%YRDIMV%NFLEVG)    ! "R/(1.+Prond)" in NH at t-dt.
REAL(KIND=JPRB) :: ZRT0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)       ! "RT" at full levels (time t).
REAL(KIND=JPRB) :: ZRT9(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)       ! "RT" at full levels (time t-dt).
REAL(KIND=JPRB) :: ZNHPPI0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)    ! "pre/prehyd" at full levels (time t).
REAL(KIND=JPRB) :: ZNHPPI9(YDGEOMETRY%YRDIM%NPROMNH,YDGEOMETRY%YRDIMV%NFLEVG)   ! "pre/prehyd" at full levels (t-dt).
REAL(KIND=JPRB) :: ZRTR0(YDGEOMETRY%YRDIM%NPROMNH,YDGEOMETRY%YRDIMV%NFLEVG)     ! ZRRED0*"T" at t.
REAL(KIND=JPRB) :: ZUVH9(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG,YYTHW9%NDIM) ! hor wind time t-dt at half levels
REAL(KIND=JPRB) :: ZSGRTL(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG),&
 & ZPSGRTL(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZSGRTM(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG),&
 & ZPSGRTM(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)

REAL(KIND=JPRB) :: ZPDEP0(YDGEOMETRY%YRDIM%NPROMNH,YDGEOMETRY%YRDIMV%NFLEVG)    ! "pre-prehyd" at full levels (time t).
REAL(KIND=JPRB) :: ZPDEPS0(YDGEOMETRY%YRDIM%NPROMNH)          ! surface "pre-prehyd" (time t).
REAL(KIND=JPRB) :: ZPDEP9(YDGEOMETRY%YRDIM%NPROMNH,YDGEOMETRY%YRDIMV%NFLEVG)    ! "pre-prehyd" at full levels (t-dt).
REAL(KIND=JPRB) :: ZDELNHPRE0(YDGEOMETRY%YRDIM%NPROMNH,YDGEOMETRY%YRDIMV%NFLEVG)! "Delta pre" at full levels (time t).
REAL(KIND=JPRB) :: ZDELNHPRE9(YDGEOMETRY%YRDIM%NPROMNH,YDGEOMETRY%YRDIMV%NFLEVG)! "Delta pre" at full levels (t-dt).
REAL(KIND=JPRB) :: ZLNNHPREF0L(YDGEOMETRY%YRDIM%NPROMNH,YDGEOMETRY%YRDIMV%NFLEVG)! zon cmp grad(PNHPRE0F)/PNHPRE0F
REAL(KIND=JPRB) :: ZLNNHPREF0M(YDGEOMETRY%YRDIM%NPROMNH,YDGEOMETRY%YRDIMV%NFLEVG)! mer cmp grad(PNHPRE0F)/PNHPRE0F
REAL(KIND=JPRB) :: ZDVER0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)     ! dver (time t)
REAL(KIND=JPRB) :: ZDVER0L(YDGEOMETRY%YRDIM%NPROMNH,YDGEOMETRY%YRDIMV%NFLEVG)   ! zonal comp grad(dver) (time t)
REAL(KIND=JPRB) :: ZDVER0M(YDGEOMETRY%YRDIM%NPROMNH,YDGEOMETRY%YRDIMV%NFLEVG)   ! merid comp grad(dver) (time t)
REAL(KIND=JPRB) :: ZDVER9(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)     ! dver (time t-dt)
REAL(KIND=JPRB) :: Z3DIVG(YDGEOMETRY%YRDIM%NPROMNH,YDGEOMETRY%YRDIMV%NFLEVG)    ! D3 (time t)

REAL(KIND=JPRB) :: ZUS0(YDGEOMETRY%YRDIM%NPROMA)              ! U_surf (time t).
REAL(KIND=JPRB) :: ZVS0(YDGEOMETRY%YRDIM%NPROMA)              ! V_surf (time t).
REAL(KIND=JPRB) :: ZUS0_L(YDGEOMETRY%YRDIM%NPROMNH)           ! zonal comp grad(U_surf) (time t)
REAL(KIND=JPRB) :: ZVS0_L(YDGEOMETRY%YRDIM%NPROMNH)           ! zonal comp grad(V_surf) (time t)
REAL(KIND=JPRB) :: ZUS0_M(YDGEOMETRY%YRDIM%NPROMNH)           ! merid comp grad(U_surf) (time t)
REAL(KIND=JPRB) :: ZVS0_M(YDGEOMETRY%YRDIM%NPROMNH)           ! merid comp grad(V_surf) (time t)
REAL(KIND=JPRB) :: ZUS9(YDGEOMETRY%YRDIM%NPROMA)              ! U_surf (time t-dt).
REAL(KIND=JPRB) :: ZVS9(YDGEOMETRY%YRDIM%NPROMA)              ! V_surf (time t-dt).
REAL(KIND=JPRB) :: ZSGRTSL(YDGEOMETRY%YRDIM%NPROMNH)          ! cf. ZPSGRTL but at the surface
REAL(KIND=JPRB) :: ZSGRTSM(YDGEOMETRY%YRDIM%NPROMNH)          ! cf. ZPSGRTM but at the surface

REAL(KIND=JPRB) :: ZGWHL(YDGEOMETRY%YRDIM%NPROMNH,0:YDGEOMETRY%YRDIMV%NFLEVG)   ! zonal comp grad(Gw) at half levels
REAL(KIND=JPRB) :: ZGWHM(YDGEOMETRY%YRDIM%NPROMNH,0:YDGEOMETRY%YRDIMV%NFLEVG)   ! merid comp grad(Gw) at half levels
REAL(KIND=JPRB) :: ZGDW0(YDGEOMETRY%YRDIM%NPROMNH,YDGEOMETRY%YRDIMV%NFLEVG)     ! 'G dw' at full levels at t
REAL(KIND=JPRB) :: ZGDW9(YDGEOMETRY%YRDIM%NPROMNH,YDGEOMETRY%YRDIMV%NFLEVG)     ! 'G dw' at full levels at t-dt
REAL(KIND=JPRB) :: ZGWHT0(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG)   ! 'Gw' at half levels at t
REAL(KIND=JPRB) :: ZGWHT9(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG)   ! 'Gw' at half levels at t-dt

REAL(KIND=JPRB) :: ZRRED0(YDGEOMETRY%YRDIM%NPROMNH,YDGEOMETRY%YRDIMV%NFLEVG)    ! reduced gas constant by (1.+Prond)
REAL(KIND=JPRB) :: ZGPHL(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG)    ! cf. PHIHL in GPGRGEO
REAL(KIND=JPRB) :: ZGPHM(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG)    ! cf. PHIHM in GPGRGEO

REAL(KIND=JPRB) :: ZOROGLL(YDGEOMETRY%YRDIM%NPROMNH)          ! M**2 * YDOROG%OROGLL
REAL(KIND=JPRB) :: ZOROGMM(YDGEOMETRY%YRDIM%NPROMNH)          ! M**2 * YDOROG%OROGMM
REAL(KIND=JPRB) :: ZOROGLM(YDGEOMETRY%YRDIM%NPROMNH)          ! M**2 * YDOROG%OROGLM

REAL(KIND=JPRB) :: ZTNDUS(YDGEOMETRY%YRDIM%NPROMNH)           ! U comp of [DV/Dt]_surf 
REAL(KIND=JPRB) :: ZTNDVS(YDGEOMETRY%YRDIM%NPROMNH)           ! V comp of [DV/Dt]_surf 

REAL(KIND=JPRB) :: ZATND_Q(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)    ! 1D model adiab Lagr tendency for "q"

REAL(KIND=JPRB) :: ZVAL(YDGEOMETRY%YRDIM%NPROMNH),ZMN,ZRCV

REAL(KIND=JPRB) :: ZTNDGWH_LAP(YDGEOMETRY%YRDIM%NPROMNH,0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZTNDGWH_OTH(YDGEOMETRY%YRDIM%NPROMNH,0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZTNDGWF_LAP(YDGEOMETRY%YRDIM%NPROMNH,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZTNDGWF_OTH(YDGEOMETRY%YRDIM%NPROMNH,YDGEOMETRY%YRDIMV%NFLEVG)

REAL(KIND=JPRB) :: ZWDLMUS0F(YDGEOMETRY%YRDIM%NPROMDLW,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB) :: ZWDLMUS0H(YDGEOMETRY%YRDIM%NPROMDLW,0:YDGEOMETRY%YRDIMV%NFLEVG) 

REAL(KIND=JPRB) :: ZONE(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG)      ! contains 1 

REAL(KIND=JPRB) :: ZEPS
REAL(KIND=JPRB) :: ZEPS2
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "cp_forcing.intfb.h"
#include "cpg_gpb_nhgeogw.intfb.h"
#include "etenc.intfb.h"
#include "gnhd3.intfb.h"
#include "gnhdlr.intfb.h"
#include "gnhgrdlr.intfb.h"
#include "gnhgrgw.intfb.h"
#include "gnhgrpre.intfb.h"
#include "gnhpre.intfb.h"
#include "gnhpreh.intfb.h"
#include "gnh_tndlagadiab_gw.intfb.h"
#include "gnh_tndlagadiab_spd.intfb.h"
#include "gnh_tndlagadiab_svd.intfb.h"
#include "gnh_tndlagadiab_uvs.intfb.h"
#include "gp_tndlagadiab_uv.intfb.h"
#include "gpcty.intfb.h"
#include "gpcty_forc.intfb.h"
#include "gpgeo.intfb.h"
#include "gpgrgeo.intfb.h"
#include "gpgrp.intfb.h"
#include "gpgrxyb.intfb.h"
#include "gpgw.intfb.h"
#include "gphluv.intfb.h"
#include "gphlwi.intfb.h"
#include "gpinislb.intfb.h"
#include "gpinozst.intfb.h"
#include "gpmpfc.intfb.h"
#include "gphpre.intfb.h"
#include "gprcp.intfb.h"
#include "gprt.intfb.h"
#include "gpnspng.intfb.h"
#include "gpspng.intfb.h"
#include "gp_spv.intfb.h"
#include "gptf2.intfb.h"
#include "gpuvs.intfb.h"
#include "gpvcmus.intfb.h"
#include "gpvcrs.intfb.h"
#include "gpvcts.intfb.h"
#include "gpvcw.intfb.h"
#include "gpxx.intfb.h"
#include "updsst.intfb.h"
#include "wrnhtrajm.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPG_GP',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, &
 & YDCSGEOM=>YDGEOMETRY%YRCSGEOM(KIBL), YDGSGEOM=>YDGEOMETRY%YRGSGEOM(KIBL), &
 & YDOROG=>YDGEOMETRY%YROROG(KIBL), YDVAB=>YDGEOMETRY%YRVAB, YDVETA=>YDGEOMETRY%YRVETA, &
 & YDVFE=>YDGEOMETRY%YRVFE)
ASSOCIATE(NDIM=>YGFL%NDIM, NDIM1=>YGFL%NDIM1, NUMFLDS=>YGFL%NUMFLDS, &
 & YA=>YGFL%YA, YCOMP=>YGFL%YCOMP, YFORC=>YGFL%YFORC, YG=>YGFL%YG, YI=>YGFL%YI, &
 & YL=>YGFL%YL, YO3=>YGFL%YO3, YQ=>YGFL%YQ, YR=>YGFL%YR, YS=>YGFL%YS, YRSPEC=> YGFL%YRSPEC, &
 & NPROMA=>YDDIM%NPROMA, NPROMDLR=>YDDIM%NPROMDLR, NPROMDLW=>YDDIM%NPROMDLW, &
 & NPROMNH=>YDDIM%NPROMNH, NPROMVC=>YDDIM%NPROMVC, &
 & NFTHER=>YRDIMF%NFTHER, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & NTOZ1D=>YRDPHY%NTOZ1D, NTOZ2D=>YRDPHY%NTOZ2D, NTOZ3D=>YRDPHY%NTOZ3D, &
 & NVCLIS=>YRDPHY%NVCLIS, NVEXTRDYN=>YRDPHY%NVEXTRDYN, &
 & NCURRENT_ITER=>YRDYN%NCURRENT_ITER, &
 & LBOUND_D3=>YRDYN%LBOUND_D3, RMAX_D3=>YRDYN%RMAX_D3, &
 & LEO3CH=>YREPHY%LEO3CH, &
 & RSTRET=>YDGEM%RSTRET, &
 & NDIMGMV=>YDGMV%NDIMGMV, NDIMGMVS=>YDGMV%NDIMGMVS, YT0=>YDGMV%YT0, &
 & YT1=>YDGMV%YT1, YT9=>YDGMV%YT9, &
 & LRSLDDH=>YRLDDH%LRSLDDH, &
 & MSLDDH_NHX=>YRMDDH%MSLDDH_NHX, MSLDDH_PD=>YRMDDH%MSLDDH_PD, &
 & MSLDDH_T=>YRMDDH%MSLDDH_T, MSLDDH_U=>YRMDDH%MSLDDH_U, &
 & MSLDDH_V=>YRMDDH%MSLDDH_V, MSLDDH_VD=>YRMDDH%MSLDDH_VD, &
 & LSPHLC=>YRPHLC%LSPHLC, &
 & MSLB2VCVWEI=>YRPTRSLB2%MSLB2VCVWEI, NFLDSLB2=>YRPTRSLB2%NFLDSLB2, &
 & YSD_VF=>YDSURF%YSD_VF, YSD_VFD=>YDSURF%YSD_VFD, YSD_VV=>YDSURF%YSD_VV, &
 & YSD_VVD=>YDSURF%YSD_VVD, YSP_RR=>YDSURF%YSP_RR, YSP_RRD=>YDSURF%YSP_RRD, &
 & YSP_SB=>YDSURF%YSP_SB, YSP_SBD=>YDSURF%YSP_SBD, YSP_SG=>YDSURF%YSP_SG, &
 & YSP_SGD=>YDSURF%YSP_SGD, &
 & LSIMPH=>YRSIMPHL%LSIMPH, LMSE=>YRARPHY%LMSE, LMPA=>YRARPHY%LMPA, &
 & NGPAR=>YRPARAR%NGPAR)

!     ------------------------------------------------------------------

!*       0.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

ZEPS=100.0_JPRB*TINY(1.0_JPRB)
ZEPS2=1.E-12_JPRB
LLSTR=(ABS(RSTRET-1.0_JPRB)>ZEPS)
LLGPXX=.NOT.(LSLAG.AND.LNHDYN.AND.(NVDVAR == 4).AND.(ND4SYS==2))

!     ------------------------------------------------------------------

!*       1.    INTERFACE TO GLOBAL ARRAYS/WORK FILES.
!              --------------------------------------


!*     1.1  TENDENCY COUPLING FOR SURFACE PRESSURE.

IF (LTENC.AND..NOT.LTWOTL) THEN
  CALL ABOR1('CPG_GP: ABOR1 CALLED: LTENC.AND..NOT.LTWOTL')
ENDIF
IF (LTENC.AND.LRWSDLR) THEN
  CALL ABOR1('CPG_GP: LRWSDLR not yet coded for LTENC')
ENDIF
IF (NSTEP > 0.AND.LTENC) THEN
  CALL ETENC(YDGEOMETRY,LD_DFISTEP,KENDC,KSTGLO,PGMVS(1,YT0%MSP),&
   & PGMVS(1,YT0%MSPL),PGMVS(1,YT0%MSPM),&
   & PGMVS(1,YT9%MSP),PGMVS(1,YT9%MSPL),PGMVS(1,YT9%MSPM))  
ENDIF                 

!*     1.3   SPONGE AT THE TOP OF THE MODEL (ACADEMIC SIMULATIONS).

! old sponge (obsolescent) for 2D models.
IF ( NSPONGE == 2 ) THEN
  CALL GPSPNG(YDGEOMETRY,KST,KEND,&
   & YDOROG%OROG,YDOROG%OROGL,YDOROG%OROGM,&
   & PGMVS(1,YT0%MSP),PGMVS(1,YT0%MSPL),PGMVS(1,YT0%MSPM),&
   & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MUL),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MVL),&
   & PGMV(1,1,YT0%MDIV),PGMV(1,1,YT0%MVOR),&
   & PGMV(1,1,YT0%MT),PGMV(1,1,YT0%MTL),PGMV(1,1,YT0%MTM),&
   & PGFL(1,1,YQ%MP),PGFL(1,1,YQ%MPL),PGFL(1,1,YQ%MPM),&
   & PGFL(1,1,YO3%MP),PGFL(1,1,YO3%MPL),PGFL(1,1,YO3%MPM),&
   & PGFL(1,1,YL%MP),PGFL(1,1,YL%MPL),PGFL(1,1,YL%MPM),&
   & PGFL(1,1,YI%MP),PGFL(1,1,YI%MPL),PGFL(1,1,YI%MPM),&
   & PGFL(1,1,YR%MP),PGFL(1,1,YS%MP),PGFL(1,1,YG%MP),&
   & PGFL(1,1,YA%MP),&
   & PGMV(1,1,YT0%MSPD),PGMV(1,1,YT0%MSPDL),PGMV(1,1,YT0%MSPDM),&
   & PGMV(1,1,YT0%MSVD),PGMV(1,1,YT0%MSVDL),PGMV(1,1,YT0%MSVDM),&
   & PGMV(1,1,YT0%MNHX),PGMV(1,1,YT0%MNHXL),PGMV(1,1,YT0%MNHXM))
ENDIF

! new sponge for 2D and 3D models (grid-point GFL only).
IF (YRSPNG%LNSPONGE) CALL GPNSPNG(NPROMA,NFLEVG,KST,KEND,PGFL)

!*     1.4   PART 2 OF TIME FILTER.

IF(NCURRENT_ITER == 0) THEN
  CALL GPTF2(YDGEOMETRY,YDGMV,&
   ! --- INPUT ---------------------------------------------------------
   & KST,KEND,LDLFSTEP,&
   ! --- INPUT for P.T0.; INPUT/OUTPUT for P.T9. -----------------------
   & PGMV,PGMVS,PGFL)
ENDIF

!*     1.5   MAP FACTOR AND SURFACE PRESSURE VARIABLES.

POROGL(KST:KEND)=YDOROG%OROGL(KST:KEND)*YDGSGEOM%GM(KST:KEND)
POROGM(KST:KEND)=YDOROG%OROGM(KST:KEND)*YDGSGEOM%GM(KST:KEND)
IF(LNHDYN) THEN
  ZOROGLL(KST:KEND)=YDOROG%OROGLL(KST:KEND)*YDGSGEOM%GM(KST:KEND)**2
  ZOROGMM(KST:KEND)=YDOROG%OROGMM(KST:KEND)*YDGSGEOM%GM(KST:KEND)**2
  ZOROGLM(KST:KEND)=YDOROG%OROGLM(KST:KEND)*YDGSGEOM%GM(KST:KEND)**2
ENDIF

IF(LLSTR) THEN
  IFLAG=0
  CALL GPMPFC(YDGMV,NPROMA,NFLEVG,KST,KEND,IFLAG,YDGSGEOM%GM,PGMV,PGMVS,PGFL)
ENDIF

CALL GP_SPV(YDGEOMETRY,.FALSE.,KST,KEND,&
 & PGMVS(1,YT0%MSP),PGMVS(1,YT0%MSPL),PGMVS(1,YT0%MSPM),&
 & PGMVS(1,YT9%MSP),PGMVS(1,YT9%MSPL),PGMVS(1,YT9%MSPM),&
 & PRE0,PRE0L,PRE0M,&
 & PRE9,ZPRE9L,ZPRE9M)

IF (NCURRENT_ITER == 0) THEN 

!*     1.6   SURFACE VARIABLES.

  IF (LDLDIAB.OR.LSPHLC.OR.LSIMPH) THEN
    PQS(KST:KEND)=0.0_JPRB
    IF(LDLFSTEP .AND. .NOT. LTWOTL) THEN
      CALL GPPOPER('SET9TO0',YDSURF,KBL=KBL)
    ENDIF
  ENDIF

  ! for AROME   
  IF (LMSE.AND.NGPAR/=0) THEN
    PGPAR(1:NPROMA,1:NGPAR) = GPARBUF (:, :, 1+(KSTGLO-1)/YDGEOMETRY%YRDIM%NPROMA)

  ENDIF

!*     1.8   OZON PHYSICO-CHEMICAL PROPERTIES AND SUBGRID SURFACE TEMPERATURE.

  IF (LDLDIAB) THEN
    IF(NTOZ3D > 0.OR.NTOZ2D > 0.OR.NTOZ1D > 0.AND.(.NOT.LEO3CH)) THEN
      CALL GPINOZST(YDGEOMETRY,KST,KEND,KSTGLO,PKOZO)
    ENDIF
  ENDIF

!*     1.9  NUDGING.

 IF(LNUDG.AND.(.NOT.LMSE)) THEN
    CALL UPDSST(NPROMA,KST,KEND,NFNUDG,YSP_SBD%NLEVS,KBL,&
     & XPNUDG,&
     & PSP_RR(1,YSP_RR%YT%MP0),&
     & PSP_SB(1,1,YSP_SB%YT%MP0),PSP_RR(1,YSP_RR%YW%MP0),&
     & PSP_SB(1,1,YSP_SB%YQ%MP0),PSP_SG(1,YSP_SG%YF%MP0),&
     & PSP_SG(1,YSP_SG%YA%MP0),PSP_SG(1,YSP_SG%YR%MP0),&
     & PSP_RR(1,YSP_RR%YIC%MP0),PSP_SB(1,1,YSP_SB%YTL%MP0),&
     & PSD_VF(1,YSD_VF%YLSM%MP),PSD_VF(1,YSD_VF%YALBF%MP),&
     & PSD_VF(1,YSD_VF%YEMISF%MP),PSD_VF(1,YSD_VF%YZ0F%MP),&
     & PSD_VV(1,YSD_VV%YZ0H%MP),PSD_VV(1,YSD_VV%YD2%MP),&
     & PSD_VV(1,YSD_VV%YIVEG%MP))
  ENDIF

ENDIF

!*     1.10  TEST Phi(jlev-1) > Phi(jlev) in the Phi-Gw NH model.

IF (LNH_GEOGW .AND. NPDVAR==3 .AND. LVERTFE) THEN
  ! Phi should increase when "eta" decreases.
  DO JLEV=2,NFLEVG
    ZVAL(KST:KEND)=PGMV(KST:KEND,JLEV-1,YT0%MSPD)&
     & -PGMV(KST:KEND,JLEV,YT0%MSPD)+(YDVAB%VBF(JLEV-1)-YDVAB%VBF(JLEV))*YDOROG%OROG(KST:KEND)
    ZMN=MINVAL(ZVAL(KST:KEND))
    IF (ZMN <= 0.0_JPRB) THEN
      CALL ABOR1('CPG_GP: Phi(jlev-1) <= Phi(jlev) in the Phi-Gw NH model')
    ENDIF
  ENDDO
  ! Phi(full level = nflevg) should be > surface orography.
  ZVAL(KST:KEND)=PGMV(KST:KEND,NFLEVG,YT0%MSPD)&
   & +(YDVAB%VBF(NFLEVG)-1.0_JPRB)*YDOROG%OROG(KST:KEND)
  ZMN=MINVAL(ZVAL(KST:KEND))
  IF (ZMN <= 0.0_JPRB) THEN
    CALL ABOR1('CPG_GP: Phi(nflevg) <= Phi(surf) in the Phi-Gw NH model')
  ENDIF
ENDIF
IF (LNH_GEOGW .AND. NPDVAR==4 .AND. LVERTFE) THEN
  ! Phi should increase when "eta" decreases.
  DO JLEV=2,NFLEVG
    ZMN=MINVAL(PGMV(KST:KEND,JLEV-1,YT0%MSPD)-PGMV(KST:KEND,JLEV,YT0%MSPD))
    IF (ZMN <= 0.0_JPRB) THEN
      CALL ABOR1('CPG_GP: Phi(jlev-1) <= Phi(jlev) in the Phi-Gw NH model')
    ENDIF
  ENDDO
  ! Phi(full level = nflevg) should be > surface orography.
  ZMN=MINVAL(PGMV(KST:KEND,NFLEVG,YT0%MSPD)-YDOROG%OROG(KST:KEND))
  IF (ZMN <= 0.0_JPRB) THEN
    CALL ABOR1('CPG_GP: Phi(nflevg) <= Phi(surf) in the Phi-Gw NH model')
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       2.    INTERFACE TO GLOBAL ARRAYS/WORK FILES.
!              --------------------------------------

!     ------------------------------------------------------------------

!*       3.    INITIALISE AUXILIARY VARIABLES.
!              -------------------------------

!---------------------------------------------------------------
!      3.1         TIME t0 CALCULATIONS for HYD or NH-PDVD model
!---------------------------------------------------------------

!*     3.1.1 COMPUTE PRE0, PXYB0, PRE0F.

IF (.NOT.LNHDYN.OR.LNH_PDVD) THEN
  CALL GPHPRE(NPROMA,NFLEVG,KST,KEND,YDVAB,PRE0,PXYB=PXYB0,PRESF=PRE0F)
ENDIF

IF (.NOT.LNHDYN.OR.LNH_PDVD) THEN

!*     3.1.2 COMPUTE ZRPRE0F AND ZXYBDER0.

  IF(LVERTFE) THEN
    DO JLEV=1,NFLEVG
      DO JROF=KST,KEND
        ZRPRE0F(JROF,JLEV)=1.0_JPRB/PRE0F(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF
  CALL GPGRXYB(NPROMA,KST,KEND,NFLEVG,.FALSE.,YDVAB,PRE0L,PRE0M,PXYB0,ZXYBDER0)

!*     3.1.3 COMPUTE "R", "Cp" AND "kap=R/Cp".

  CALL GPRCP(NPROMA,KST,KEND,NFLEVG,PGFL=PGFL,PCP=PRCP0(1,1,YYTRCP0%M_CP),&
   & PR=PRCP0(1,1,YYTRCP0%M_R),PKAP=PRCP0(1,1,YYTRCP0%M_KAP))  

!*     3.1.4 COMPUTES "RT" AND ITS GRADIENT.
  IF(YRSPEC%LGP) THEN
    CALL GPRT(LSPRT,NPROMA,KST,KEND,NFLEVG,RD,RV,&
     & PRCP0(1,1,YYTRCP0%M_R),PGMV(1,1,YT0%MT),PGMV(1,1,YT0%MTL),PGMV(1,1,YT0%MTM),&
     & PGFL(1,1,YQ%MPL),PGFL(1,1,YQ%MPM),&
     & ZRT0,PRT0L,PRT0M,PGFL(1,1,YRSPEC%MPL),PGFL(1,1,YRSPEC%MPM))  
  ELSE
    CALL GPRT(LSPRT,NPROMA,KST,KEND,NFLEVG,RD,RV,&
     & PRCP0(1,1,YYTRCP0%M_R),PGMV(1,1,YT0%MT),PGMV(1,1,YT0%MTL),PGMV(1,1,YT0%MTM),&
     & PGFL(1,1,YQ%MPL),PGFL(1,1,YQ%MPM),&
     & ZRT0,PRT0L,PRT0M)  
  ENDIF
!*     3.1.5 COMPUTE QUANTITIES NECESSARY FOR OPTION LVERCOR=.T..

  IF (LVERCOR) THEN
    CALL GPVCTS(NPROMVC,KST,KEND,NFLEVG,PXYB0(1,1,YYTXYB0%M_RTGR),PRE0F,PRE0L,PRE0M,ZVCTS0F)
    CALL GPVCRS(NPROMVC,KST,KEND,NFLEVG,&
     & PRE0F,PRE0,PVCRS0,PRTGR=PXYB0(1,1,YYTXYB0%M_RTGR),PREHYDSL=PRE0L,PREHYDSM=PRE0M)
    CALL GPVCMUS(YDGEOMETRY%YREGEO,NPROMVC,KST,KEND,NFLEVG,&
     & YDGSGEOM%RCORIC,YDGSGEOM%GNORDL,YDGSGEOM%GNORDM,PVCRS0(1,1,YYTVC0%M_VCASRSF),PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),&
     & ZVCMUS0F,&
     & PGNORDLCL=YDGSGEOM%GNORDLCL,PGNORDMCL=YDGSGEOM%GNORDMCL,PGNORDMCM=YDGSGEOM%GNORDMCM,&
     & PRATATH=YDCSGEOM%RATATH,PRATATX=YDCSGEOM%RATATX,&
     & PUFL=PGMV(1,1,YT0%MUL),PVFL=PGMV(1,1,YT0%MVL),&
     & PDIVF=PGMV(1,1,YT0%MDIV),PVORF=PGMV(1,1,YT0%MVOR),&
     & PVCRSSAFL=PVCRS0(1,1,YYTVC0%M_VCRSSAFL),PVCRSSAFM=PVCRS0(1,1,YYTVC0%M_VCRSSAFM),&
     & PVCMUSFL=ZVCMUS0FL,PVCMUSFM=ZVCMUS0FM)
  ENDIF
  IF (.NOT.LVERCOR) THEN
    ZVCTS0F(1:NPROMVC,1:NFLEVG,1:3)=0.0_JPRB
    PVCRS0(1:NPROMVC,1:NFLEVG,YYTVC0%M_VCRSSAF)=1.0_JPRB
    PVCRS0(1:NPROMVC,0:NFLEVG,YYTVC0%M_VCRSSAH)=1.0_JPRB
    PVCRS0(1:NPROMVC,1:NFLEVG,YYTVC0%M_VCASRSF)=1.0_JPRB
    PVCRS0(1:NPROMVC,0:NFLEVG,YYTVC0%M_VCASRSH)=1.0_JPRB
    PVCRS0(1:NPROMVC,1:NFLEVG,YYTVC0%M_VCRSSAFL)=0.0_JPRB
    PVCRS0(1:NPROMVC,1:NFLEVG,YYTVC0%M_VCRSSAFM)=0.0_JPRB
    ZVCMUS0F(1:NPROMVC,1:NFLEVG)=0.0_JPRB
    ZVCMUS0FL(1:NPROMVC,1:NFLEVG)=0.0_JPRB
    ZVCMUS0FM(1:NPROMVC,1:NFLEVG)=0.0_JPRB
  ENDIF

!*     3.1.6 COMPUTE QUANTITIES FOR NH MODEL.

  IF (LNHDYN) THEN
    CALL GNHPRE(YDGEOMETRY,NPROMA,NFLEVG,KST,KEND,PGMV(1,1,YT0%MSPD),PRE0F,&
     & PNHPRE0F,ZNHPPI0,ZRNHPPI0,ZPDEP0)
    DO JLEV=1,NFLEVG
      ZRRED0(KST:KEND,JLEV)=PRCP0(KST:KEND,JLEV,YYTRCP0%M_R)/ZNHPPI0(KST:KEND,JLEV)
      ZRTR0(KST:KEND,JLEV)=ZRRED0(KST:KEND,JLEV)*PGMV(KST:KEND,JLEV,YT0%MT)
    ENDDO
    CALL GNHPREH(YDGEOMETRY,NPROMA,NFLEVG,KST,KEND,PGMV(1,1,YT0%MSPD),PRE0,&
     & PXYB0(1,1,YYTXYB0%M_DELP),PXYB0(1,1,YYTXYB0%M_LNPR),ZNHPPI0,PNHPRE0F,PNHPRE0H,ZDELNHPRE0)
    CALL GNHGRPRE(YDGEOMETRY,NPROMA,NFLEVG,KST,KEND,PXYB0(1,1,YYTXYB0%M_RTGR),PRE0L,PRE0M,&
     & PNHPRE0F,PGMV(1,1,YT0%MSPDL),PGMV(1,1,YT0%MSPDM),&
     & ZNHPRE0L,ZNHPRE0M,ZLNNHPREF0L,ZLNNHPREF0M,PQCHA0L,PQCHA0M)
  ELSE
    ZNHPPI0(1:NPROMA,1:NFLEVG)=1.0_JPRB
    ZRNHPPI0(1:NPROMA,1:NFLEVG)=1.0_JPRB
    ZNHPRE0L(1:NPROMNH,1:NFLEVG)=0.0_JPRB
    ZNHPRE0M(1:NPROMNH,1:NFLEVG)=0.0_JPRB
  ENDIF

!*     3.1.7a COMPUTES THE RADIUS "r" , THE GEOPOTENTIAL HEIGHT "gz"
!             AND THEIR GRADIENTS IF LRWSDLR=T.

  ! In this case we must compute these quantities before the call to GPCTY
  ! because we use PRDLR0 in GPCTY, and nothing is done in 3.1.8.
  IF (LNHDYN.AND.LRWSDLR) THEN
    ! "r/a", "a/r" and geopotential height.
    CALL GNHDLR(YDGEOMETRY,NPROMA,NFLEVG,KST,KEND,PGMV(1,1,YT0%MT),PRCP0(1,1,YYTRCP0%M_R),ZRNHPPI0,&
     & PXYB0(1,1,YYTXYB0%M_LNPR),PXYB0(1,1,YYTXYB0%M_ALPH),YDOROG%OROG,PRDLR0,PHIH=PHI0,PHIF=PHIF0)
    ! "grad(r/a)" and gradient of geopotential height.
    CALL GNHGRDLR(YDGEOMETRY,NPROMA,NFLEVG,KST,KEND,&
     & PGMV(1,1,YT0%MT),PRCP0(1,1,YYTRCP0%M_R),ZRNHPPI0,PRT0L,PRT0M,&
     & PXYB0(1,1,YYTXYB0%M_LNPR),PXYB0(1,1,YYTXYB0%M_ALPH),ZXYBDER0,&
     & PQCHA0L,PQCHA0M,POROGL,POROGM,PRDLR0,&
     & PHI0FL,PHI0FM,ZGPHL,ZGPHM)
  ENDIF

!*     3.1.7b COMPUTES "mus" AT FULL LEVELS 

  ! 'mus' terms in the RHS of 'Gw' equation.
  IF (LRWSDLW.AND.(.NOT.LRWSDLR)) THEN
    ZONE(KST:KEND,1:NFLEVG)=1.0_JPRB
    CALL GPVCMUS(YDGEOMETRY%YREGEO,NPROMA,KST,KEND,NFLEVG,&
     & YDGSGEOM%RCORIC,YDGSGEOM%GNORDL,YDGSGEOM%GNORDM,ZONE(1,1),PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),&
     & ZWDLMUS0F)  
  ELSEIF (LRWSDLW.AND.LRWSDLR) THEN
    CALL GPVCMUS(YDGEOMETRY%YREGEO,NPROMA,KST,KEND,NFLEVG,&
     & YDGSGEOM%RCORIC,YDGSGEOM%GNORDL,YDGSGEOM%GNORDM,PRDLR0(1,1,JP_ASRF),&
     & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),&
     & ZWDLMUS0F)  
  ENDIF

!*     3.1.7c COMPUTATION OF SOME VERTICAL VELOCITIES.
!*           Solve continuity equation
!            Computation of the vertical velocities "etapt (d prehyd / d eta)"
!            "omega/prehyd" and "W".

  CALL GPCTY(YDVFE,NPROMA,NPROMVC,KST,KEND,NFLEVG,LVERCOR,LRUBC,YDVAB,YDVETA,&
   & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MDIV),PGMV(1,1,YT0%MEDOT),&
   & PXYB0,PRE0L,PRE0M,PVCRS0,ZRPRE0F,PCTY0,&
   & LDRWSDLR=LRWSDLR,PRDLR=PRDLR0)
  
  ! Diagnostics of gravity wave noise reflected in surface pressure tendency
  IF(LGWDIAGS_ON) THEN
    CALL UPDATE_GWDIAG(YDGEOMETRY,NPROMA,NFLEVG,KEND,NSTEP,KSTGLO,PRE0,PCTY0(1,1,YYTCTY0%M_DIVDP))
  ENDIF

  ! Overwrite PCTY0 for "EVEL" and "VVEL" with large scale forced values in case
  ! of 1D model (SCUM)
  ! (in SCUM, these are 0 in GPCTY)
  IF ( LSFORC .AND. (LSW_FRC.OR.LSOMEGA_FRC) ) THEN
    CALL GPCTY_FORC(YDGEOMETRY,KST, KEND, PGFL(1,1,YFORC(1)%MP),&
     & PRE0F, PGMV(1,1,YT0%MT), PRCP0(1,1,YYTRCP0%M_R),&
     & PCTY0(1,0,YYTCTY0%M_EVEL),PCTY0(1,1,YYTCTY0%M_VVEL))
  ENDIF

  IF (LVERCOR) THEN
    CALL GPVCW(NPROMVC,KST,KEND,NFLEVG,ZVCTS0F(1,1,1),PCTY0(1,1,YYTCTY0%M_VVEL),PVCW0F)
  ELSE
    PVCW0F(1:NPROMVC,1:NFLEVG)=0.0_JPRB
  ENDIF

!*     3.1.8 COMPUTES THE GEOPOTENTIAL HEIGHT "gz" AND ITS GRADIENT.

  ! * "gz" at full levels and half levels.

  IF(LNHDYN.AND.(.NOT.LRWSDLR)) THEN
    PHI0(KST:KEND,NFLEVG)=YDOROG%OROG(KST:KEND)
    CALL GPGEO(NPROMA,KST,KEND,NFLEVG,PHI0,PHIF0,PGMV(1,1,YT0%MT),&
     & ZRRED0,PXYB0(1,1,YYTXYB0%M_LNPR),PXYB0(1,1,YYTXYB0%M_ALPH),&
     & YDGEOMETRY%YRVERT_GEOM)  
  ELSEIF(.NOT.LNHDYN) THEN
    PHI0(KST:KEND,NFLEVG)=YDOROG%OROG(KST:KEND)
    CALL GPGEO(NPROMA,KST,KEND,NFLEVG,PHI0,PHIF0,PGMV(1,1,YT0%MT),&
     & PRCP0(1,1,YYTRCP0%M_R),PXYB0(1,1,YYTXYB0%M_LNPR),PXYB0(1,1,YYTXYB0%M_ALPH),&
     & YDGEOMETRY%YRVERT_GEOM)  
  ENDIF

  ! * "grad gz" at full levels and half levels.

  IF((LNHDYN.AND.(.NOT.LRWSDLR)).OR.(.NOT.LNHDYN)) THEN
    CALL GPGRGEO(YDGEOMETRY,LNHDYN,&
     & NPROMA,KST,KEND,NFLEVG,&
     & ZRNHPPI0,PGMV(1,1,YT0%MT),PRCP0(1,1,YYTRCP0%M_R),PRT0L,PRT0M,&
     & PXYB0(1,1,YYTXYB0%M_LNPR),PXYB0(1,1,YYTXYB0%M_ALPH),ZXYBDER0,&
     & PQCHA0L,PQCHA0M,&
     & POROGL,POROGM,&
     & PHI0FL,PHI0FM,ZGPHL,ZGPHM)
  ENDIF

!*     3.1.9 COMPUTES KINETIC ENERGY.

  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      PKENE0(JROF,JLEV)=0.5_JPRB* (&
       & PGMV(JROF,JLEV,YT0%MU)**2+PGMV(JROF,JLEV,YT0%MV)**2)  
    ENDDO
  ENDDO

!*     3.1.10 COMPUTES HALF-LEVEL WINDS.

  ! Testing the cases where we actually need them becomes very tricky,
  ! so for simplicity they are always computed, even when not used.
  CALL GPHLWI(YDGEOMETRY%YRDIMV,NPROMA,KST,KEND,PXYB0(1,1,YYTXYB0%M_LNPR),PXYB0(1,1,YYTXYB0%M_ALPH),PUVH0(1,1,YYTHW0%M_WWI))
  CALL GPHLUV(YDGEOMETRY%YRDIMV,NPROMA,KST,KEND,PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PUVH0)  

  ! 'mus' terms in the RHS of 'Gw' equation.
  IF (LRWSDLW.AND.(.NOT.LRWSDLR)) THEN
    ZONE(KST:KEND,0:NFLEVG)=1.0_JPRB
    CALL GPVCMUS(YDGEOMETRY%YREGEO,NPROMA,KST,KEND,NFLEVG+1,&
     & YDGSGEOM%RCORIC,YDGSGEOM%GNORDL,YDGSGEOM%GNORDM,ZONE(1,0),PUVH0(1,0,YYTHW0%M_UH),PUVH0(1,0,YYTHW0%M_VH),&
     & ZWDLMUS0H)  
  ELSEIF (LRWSDLW.AND.LRWSDLR) THEN
    CALL GPVCMUS(YDGEOMETRY%YREGEO,NPROMA,KST,KEND,NFLEVG+1,&
     & YDGSGEOM%RCORIC,YDGSGEOM%GNORDL,YDGSGEOM%GNORDM,PRDLR0(1,0,JP_ASRH),PUVH0(1,0,YYTHW0%M_UH),PUVH0(1,0,YYTHW0%M_VH),&
     & ZWDLMUS0H)  
  ENDIF

  LLDER=LNHDYN
  CALL GPUVS(NFLEVG,NPROMA,KST,KEND,LLDER,&
   & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),ZUS0,ZVS0,&
   & PDIVF=PGMV(1,1,YT0%MDIV),PVORF=PGMV(1,1,YT0%MVOR),&
   & PUFL=PGMV(1,1,YT0%MUL),PVFL=PGMV(1,1,YT0%MVL),&
   & PUS_L=ZUS0_L,PVS_L=ZVS0_L,PUS_M=ZUS0_M,PVS_M=ZVS0_M)

!*     3.1.12 COMPUTES THE PRESSURE FORCE FOR THE RHS OF MOMENTUM EQN.

  CALL GPGRP(&
   ! --- INPUT ----------------------------------------------------------------
   & YDGEOMETRY,LVERCOR,&
   & NPROMA,NPROMVC,NPROMNH,KST,KEND,NFLEVG,&
   & ZRT0,PRT0L,PRT0M,PRE0L,PRE0M,PXYB0,ZXYBDER0,&
   & ZDELNHPRE0,ZLNNHPREF0L,ZLNNHPREF0M,&
   & ZRNHPPI0,PQCHA0L,PQCHA0M,&
   & ZGPHL,ZGPHM,PHI0FL,PHI0FM,&
   & ZVCTS0F,ZVCMUS0F,ZVCMUS0FL,ZVCMUS0FM,&
   ! --- OUTPUT ---------------------------------------------------------------
   & ZPSGRTL,ZPSGRTM,&
   ! --- OPTIONAL -------------------------------------------------------------
   & LDRWSDLR=LRWSDLR,PRDLR=PRDLR0)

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

  IF( LNHDYN ) THEN
    ! * In the NH model, ZPSGRT(L,M) at jlev=NFLEVG is copied in ZSGRTS(L,M).
    ZSGRTSL(KST:KEND)=ZPSGRTL(KST:KEND,NFLEVG)
    ZSGRTSM(KST:KEND)=ZPSGRTM(KST:KEND,NFLEVG)
  ENDIF

!*     3.1.13 COMPUTES TERM "NHX".

  ! * Currently we need it:
  !   - in the hydrostatic model if LMPA=T
  !   - in the NH model.
  IF (LLGPXX) THEN
    CALL GPXX(&
     ! --- INPUT -------------------------------------------------------------
     & YDGEOMETRY,NFLEVG,NPROMA,KST,KEND,ZGPHL,ZGPHM,PHI0FL,PHI0FM,&
     & PXYB0(1,1,YYTXYB0%M_LNPR),ZNHPPI0,PGMV(1,1,YT0%MT),PRCP0(1,1,YYTRCP0%M_R),&
     & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PUVH0(1,0,YYTHW0%M_UH),PUVH0(1,0,YYTHW0%M_VH),&
     ! --- OUTPUT ------------------------------------------------------------
     & PNHXT0,LDRWSDLR=LRWSDLR,PRDLR=PRDLR0)
  ELSE
    PNHXT0(KST:KEND,1:NFLEVG)=PGMV(KST:KEND,1:NFLEVG,YT0%MNHX)
  ENDIF

!*     3.1.14 COMPUTES dver AND grad(dver).

  ! * Currently we need it:
  !   - in the hydrostatic model if LMPA=T
  !   - in the NH model.

  IF (LNHDYN) THEN
    IF (NVDVAR == 3) THEN
      ZDVER0(KST:KEND,1:NFLEVG)=PGMV(KST:KEND,1:NFLEVG,YT0%MSVD)
      IF ((.NOT.LGWADV).OR.L3DTURB) THEN
        ZDVER0L(KST:KEND,1:NFLEVG)=PGMV(KST:KEND,1:NFLEVG,YT0%MSVDL)
        ZDVER0M(KST:KEND,1:NFLEVG)=PGMV(KST:KEND,1:NFLEVG,YT0%MSVDM)
      ENDIF
    ELSEIF (NVDVAR == 4) THEN
      ZDVER0(KST:KEND,1:NFLEVG)=&
       & PGMV(KST:KEND,1:NFLEVG,YT0%MSVD)-PNHXT0(KST:KEND,1:NFLEVG)
      IF ((.NOT.LGWADV).OR.L3DTURB) THEN
        ZDVER0L(KST:KEND,1:NFLEVG)=PGMV(KST:KEND,1:NFLEVG,YT0%MSVDL)-&
         & PGMV(KST:KEND,1:NFLEVG,YT0%MNHXL)
        ZDVER0M(KST:KEND,1:NFLEVG)=PGMV(KST:KEND,1:NFLEVG,YT0%MSVDM)-&
         & PGMV(KST:KEND,1:NFLEVG,YT0%MNHXM)
      ENDIF
    ENDIF
  ELSE
    ! dver_hyd=-(R/Rd)*(D+X+(cv/cp)(omega/prehyd))
    DO JLEV=1,NFLEVG
      DO JROF=KST,KEND
        ZDVER0(JROF,JLEV)=-(PRCP0(JROF,JLEV,YYTRCP0%M_R)/RD)*(PGMV(JROF,JLEV,YT0%MDIV)&
         & +PNHXT0(JROF,JLEV)+(1.0_JPRB-PRCP0(JROF,JLEV,YYTRCP0%M_KAP))*PCTY0(JROF,JLEV,YYTCTY0%M_VVEL))
      ENDDO
    ENDDO
  ENDIF

!*     3.1.16 COMPUTES term [Gw].

  ! * Currently we need it:
  !   - in the hydrostatic model in some cases (full level only).
  !   - in the NH model (full lev or half lev or both according to the option).
  !   At least, full level values and surface value are always computed.
  LLGWF0=.TRUE.
  LLGDWI=.FALSE.
  IF (LNHDYN.AND.LGWADV.AND.LVERTFE.AND.LVFE_GW) THEN
    ! PGDW is required (at least for SL2TL)
    CALL GPGW(YDGEOMETRY,NFLEVG,NPROMA,KST,KEND,LLGWF0,LLGDWI,&
     & POROGL,POROGM,PXYB0(1,1,YYTXYB0%M_LNPR),PXYB0(1,1,YYTXYB0%M_ALPH),ZUS0,ZVS0,&
     & PGMV(1,1,YT0%MT),ZDVER0,ZRNHPPI0,ZGWHT0,PGWFT0,&
     & LDRWSDLR=LRWSDLR,LDRWSDLR2=LRWSDLR2,PRDLR=PRDLR0,PGDW=ZGDW0)
  ELSE
    CALL GPGW(YDGEOMETRY,NFLEVG,NPROMA,KST,KEND,LLGWF0,LLGDWI,&
     & POROGL,POROGM,PXYB0(1,1,YYTXYB0%M_LNPR),PXYB0(1,1,YYTXYB0%M_ALPH),ZUS0,ZVS0,&
     & PGMV(1,1,YT0%MT),ZDVER0,ZRNHPPI0,ZGWHT0,PGWFT0,&
     & LDRWSDLR=LRWSDLR,LDRWSDLR2=LRWSDLR2,PRDLR=PRDLR0)
  ENDIF
  IF (LNHDYN.AND.LGWADV) THEN
    IF (LVERTFE.AND.LVFE_GW) THEN
      PGWT0(KST:KEND,1:NFLEVG)=PGWFT0(KST:KEND,1:NFLEVG)
    ELSE
      PGWT0(KST:KEND,1:NFLEVG)=ZGWHT0(KST:KEND,0:NFLEVG-1)
    ENDIF
  ENDIF
  IF (LTWOTL.AND.LNHDYN.AND.LRDBBC) THEN
    IF (LRWSDLR.AND.LRWSDLR2) THEN
      ! PGWS contains (r**2/a**2)_surf (Gw)_surf
      DO JROF=KST,KEND
        PGWS(JROF)=PRDLR0(JROF,NFLEVG,JP_ASRH)*PRDLR0(JROF,NFLEVG,JP_ASRH)&
         & *ZGWHT0(JROF,NFLEVG)
      ENDDO
    ELSE
      ! PGWS contains (Gw)_surf
      PGWS(KST:KEND)=ZGWHT0(KST:KEND,NFLEVG)
    ENDIF
  ENDIF

  ! "w" for inertia terms in Wood and Staniforth deep-layer eqns.
  IF (LRWSDLW) THEN
    PWDLW0F(KST:KEND,1:NFLEVG)=PGWFT0(KST:KEND,1:NFLEVG)/RG
  ENDIF

!*     3.1.17 COMPUTES grad(Gw) (NH model).

  IF (LNHDYN.AND.((.NOT.LGWADV).OR.L3DTURB)) THEN
    LLDER=L3DTURB
    CALL GNHGRGW(&
     ! --- INPUT --------------------------------------------------------------
     & YDGEOMETRY,NPROMA,NFLEVG,KST,KEND,LLDER,&
     & PGMV(1,1,YT0%MT),PGMV(1,1,YT0%MTL),PGMV(1,1,YT0%MTM),&
     & ZDVER0,ZDVER0L,ZDVER0M,ZRNHPPI0,PQCHA0L,PQCHA0M,&
     & PXYB0(1,1,YYTXYB0%M_LNPR),PXYB0(1,1,YYTXYB0%M_ALPH),ZXYBDER0,&
     & ZUS0,ZVS0,ZUS0_L,ZVS0_L,ZUS0_M,ZVS0_M,&
     & POROGL,POROGM,ZOROGLM,ZOROGLL,ZOROGMM,&
     ! --- OUTPUT -------------------------------------------------------------
     & PGWFL,PGWFM,ZGWHL,ZGWHM&
     & )
  ENDIF

!*     3.1.18 COMPUTES D3 (NH model).

  IF (LNHDYN) THEN
    CALL GNHD3(NFLEVG,NPROMA,KST,KEND,&
     & PGMV(1,1,YT0%MDIV),PNHXT0,ZDVER0,PRCP0(1,1,YYTRCP0%M_R),RMAX_D3,LBOUND_D3,Z3DIVG,PRDLR=PRDLR0)
  ENDIF

!*     3.1.19 COMPUTES pre/(Rd T prehyd [Delta log(prehyd)]) at t. (NH model).

  IF (LNHDYN.AND.(.NOT.LGWADV)) THEN
    ! ky: caution, PRDPHI is currently computed with R instead of Rd (by error),
    !  but Rd would be the right value.
    !  The right code should be:
    !  PRDPHI(.,.)=1.0_JPRB/(PXYB0(.,.,YYTXYB0%M_LNPR)*RD*PGMV(.,.,YT0%MT)*ZRNHPPI0(.,.))
    DO JLEV=1,NFLEVG
      DO JROF=KST,KEND
        PRDPHI(JROF,JLEV)=1.0_JPRB/(PXYB0(JROF,JLEV,YYTXYB0%M_LNPR)*ZRTR0(JROF,JLEV))
      ENDDO
    ENDDO
  ENDIF

!*     3.1.20a COMPUTES [D V/Dt].

  ! Pressure gradient term + explicit Coriolis + Rayleigh friction
  CALL GP_TNDLAGADIAB_UV(YDGEOMETRY,YDGMV,KST,KEND,YDGSGEOM%RCORI,YDGSGEOM%RCORIC,&
   & YDGSGEOM%GNORDL,YDGSGEOM%GNORDM,&
   & PVCRS0(1,1,YYTVC0%M_VCASRSF),PRDLR0,ZPSGRTL,ZPSGRTM,&
   & PVCW0F,PWDLW0F,PGMV,PATND(1,1,YYTTND%M_TNDU),PATND(1,1,YYTTND%M_TNDV),&
   & PATND(1,1,YYTTND%M_TNDU_NOC),PATND(1,1,YYTTND%M_TNDV_NOC),&
   & PATND(1,1,YYTTND%M_TNDASRU),PATND(1,1,YYTTND%M_TNDASRV))

!*     3.1.20b COMPUTES [D V_surf/Dt] (NH model).

  IF (LNHDYN.AND.(.NOT.LGWADV)) THEN
    CALL GNH_TNDLAGADIAB_UVS(&
     ! --- INPUT -------------------------------------------------------------
     & NPROMA,KST,KEND,LRPLANE,&
     & YDGSGEOM%RCORI,YDGSGEOM%RCORIC,YDCSGEOM%RATATX,YDCSGEOM%RATATH,&
     & YDGSGEOM%GNORDL,YDGSGEOM%GNORDM,&
     & ZUS0,ZVS0,ZSGRTSL,ZSGRTSM,ZGWHT0(1,NFLEVG),&
     ! --- OUTPUT ------------------------------------------------------------
     & ZTNDUS,ZTNDVS&
     & )
  ENDIF

!*     3.1.21 COMPUTES [D(Gw)/Dt] (NH model).

  IF (LNHDYN) THEN
    IF (LNH_PDVD.AND.LGWADV) THEN
      IF (LVFE_GW) THEN
        CALL GNH_TNDLAGADIAB_GW(YDGEOMETRY,NFLEVG,NPROMA,KST,KEND,&
         & PDELP=PXYB0(1,1,YYTXYB0%M_DELP),PDELNHPRE=ZDELNHPRE0,PMUSF=ZWDLMUS0F,PRDLR=PRDLR0,&
         & PTNDGWF_LAP=ZTNDGWF_LAP,PTNDGWF_OTH=ZTNDGWF_OTH,PDBBC=PDBBC)
        DO JLEV=1,NFLEVG
          DO JROF=KST,KEND
            PATND(JROF,JLEV,YYTTND%M_TNDGW)=ZTNDGWF_LAP(JROF,JLEV)+ZTNDGWF_OTH(JROF,JLEV)
          ENDDO
        ENDDO
      ELSE
        CALL GNH_TNDLAGADIAB_GW(YDGEOMETRY,NFLEVG,NPROMA,KST,KEND,&
         & PDEP=ZPDEP0,PREF=PRE0F,PREH=PRE0,PMUSH=ZWDLMUS0H,PRDLR=PRDLR0,&
         & PTNDGWH_LAP=ZTNDGWH_LAP,PTNDGWH_OTH=ZTNDGWH_OTH)
        DO JLEV=1,NFLEVG
          DO JROF=KST,KEND
            PATND(JROF,JLEV,YYTTND%M_TNDGW)=ZTNDGWH_LAP(JROF,JLEV-1)+ZTNDGWH_OTH(JROF,JLEV-1)
          ENDDO
        ENDDO
      ENDIF
    ELSEIF (LNH_PDVD.AND..NOT.LGWADV) THEN
      IF (LVFE_GW) THEN
        CALL GNH_TNDLAGADIAB_GW(YDGEOMETRY,NFLEVG,NPROMA,KST,KEND,&
         & POROGL=POROGL,POROGM=POROGM,&
         & POROGLM=ZOROGLM,POROGLL=ZOROGLL,POROGMM=ZOROGMM,&
         & PUS=ZUS0,PVS=ZVS0,PTNDUS=ZTNDUS,PTNDVS=ZTNDVS,&
         & PDEP=ZPDEP0,PREF=PRE0F,PREH=PRE0,&
         & PDELP=PXYB0(1,1,YYTXYB0%M_DELP),PDELNHPRE=ZDELNHPRE0,&
         & PMUSF=ZWDLMUS0F,PRDLR=PRDLR0,&
         & PTNDGWH_LAP=ZTNDGWH_LAP,PTNDGWF_OTH=ZTNDGWF_OTH,PDBBC=PDBBC)
      ELSE
        DO JROF=KST,KEND
          ZPDEPS0(JROF)=PNHPRE0H(JROF,NFLEVG)-PRE0(JROF,NFLEVG)
        ENDDO
        CALL GNH_TNDLAGADIAB_GW(YDGEOMETRY,NFLEVG,NPROMA,KST,KEND,&
         & POROGL=POROGL,POROGM=POROGM,&
         & POROGLM=ZOROGLM,POROGLL=ZOROGLL,POROGMM=ZOROGMM,&
         & PUS=ZUS0,PVS=ZVS0,PTNDUS=ZTNDUS,PTNDVS=ZTNDVS,&
         & PDEP=ZPDEP0,PDEPS=ZPDEPS0,PREF=PRE0F,PREH=PRE0,&
         & PMUSH=ZWDLMUS0H,PRDLR=PRDLR0,&
         & PTNDGWH_LAP=ZTNDGWH_LAP,PTNDGWH_OTH=ZTNDGWH_OTH,PDBBC=PDBBC)
      ENDIF
    ELSEIF (LNH_GEOGW) THEN
      CALL GNH_TNDLAGADIAB_GW(YDGEOMETRY,NFLEVG,NPROMA,KST,KEND,&
       & POROGL=POROGL,POROGM=POROGM,&
       & POROGLM=ZOROGLM,POROGLL=ZOROGLL,POROGMM=ZOROGMM,&
       & PUS=ZUS0,PVS=ZVS0,PTNDUS=ZTNDUS,PTNDVS=ZTNDVS,&
       & PDEP=ZPDEP0,PREF=PRE0F,PREH=PRE0,&
       & PTNDGWH_LAP=ZTNDGWH_LAP,PTNDGWH_OTH=ZTNDGWH_OTH,&
       & PTNDGWF_OTH=ZTNDGWF_OTH,PDBBC=PDBBC)
    ENDIF
  ENDIF

!*     3.1.22 COMPUTES [D(pressure departure variable)/Dt] (NH model).

  IF (LNHDYN) THEN
    CALL GNH_TNDLAGADIAB_SPD(&
     ! --- INPUT -------------------------------------------------------------
     & YDGEOMETRY,NFLEVG,NPROMA,KST,KEND,&
     & PRCP0(1,1,YYTRCP0%M_KAP),Z3DIVG,PCTY0(1,1,YYTCTY0%M_VVEL),PGWFT0,&
     & PCTY0(1,0,YYTCTY0%M_EVEL),PXYB0(1,1,YYTXYB0%M_RDELP),PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),YDOROG%OROG,POROGL,POROGM,&
     ! --- OUTPUT ------------------------------------------------------------
     & PATND(1,1,YYTTND%M_TNDPD&
     & ) )
  ENDIF

!*     3.1.23 COMPUTES [D(vertical divergence variable)/Dt] (NH model).

  IF (LNHDYN.AND.(.NOT.LGWADV)) THEN
    ! Remark: PATND(.,.,YYTTND%M_TNDVD) is useless (and not computed) if LGWADV.
    CALL GNH_TNDLAGADIAB_SVD(&
     ! --- INPUT -------------------------------------------------------------
     & YDGEOMETRY,NFLEVG,NPROMA,KST,KEND,&
     & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PUVH0(1,0,YYTHW0%M_UH),PUVH0(1,0,YYTHW0%M_VH),&
     & PRDPHI,ZGWHT0,PGWFT0,ZGWHL,ZGWHM,PGWFL,PGWFM,ZDVER0,PGMV(1,1,YT0%MDIV),Z3DIVG,&
     & ZTNDGWH_LAP,ZTNDGWH_OTH,ZTNDGWF_OTH,&
     & ZPDEP0,PRE0,PRE0F,PXYB0(1,1,YYTXYB0%M_DELP),PXYB0(1,1,YYTXYB0%M_LNPR),PRDLR0,&
     ! --- OUTPUT ------------------------------------------------------------
     & PATND(1,1,YYTTND%M_TNDVD&
     & ) )
  ENDIF

!*     3.1.24 COMPUTES [DT/Dt].

  DO JLEV=1,NFLEVG
    IF (LNHDYN) THEN
      DO JROF=KST,KEND
        ZRCV=1.0_JPRB/(1.0_JPRB-PRCP0(JROF,JLEV,YYTRCP0%M_KAP))-1.0_JPRB
        PATND(JROF,JLEV,YYTTND%M_TNDT)=-ZRCV*PGMV(JROF,JLEV,YT0%MT)*Z3DIVG(JROF,JLEV)
      ENDDO
    ELSE
      DO JROF=KST,KEND
        PATND(JROF,JLEV,YYTTND%M_TNDT)=&
         & PRCP0(JROF,JLEV,YYTRCP0%M_KAP)*PGMV(JROF,JLEV,YT0%MT)*PCTY0(JROF,JLEV,YYTCTY0%M_VVEL)
      ENDDO
    ENDIF
  ENDDO

ENDIF

!---------------------------------------------------------------
!      3.2         TIME t9 CALCULATIONS for HYD or NH-PDVD model
!---------------------------------------------------------------

IF ((.NOT.LNHDYN.OR.LNH_PDVD).AND. (&
 & .NOT.LTWOTL .AND. NCURRENT_ITER == 0)) THEN

!*     3.2.1 COMPUTE PRE9, PXYB9, PRE9F.

  CALL GPHPRE(NPROMA,NFLEVG,KST,KEND,YDVAB,PRE9,PXYB=PXYB9,PRESF=PRE9F)

!*     3.2.3 COMPUTE "R", "Cp" AND "Kap=R/Cp".

  CALL GPRCP(NPROMA,KST,KEND,NFLEVG,PGFL=PGFL,KGFLTYP=9,PCP=PRCP9(1,1,YYTRCP9%M_CP),&
   & PR=PRCP9(1,1,YYTRCP9%M_R))

!*     3.2.4 COMPUTE "RT".

  ZRT9(KST:KEND,1:NFLEVG)=PGMV(KST:KEND,1:NFLEVG,YT9%MT)*PRCP9(KST:KEND,1:NFLEVG,YYTRCP9%M_R)

!*     3.2.5 COMPUTE QUANTITIES NECESSARY FOR OPTION LVERCOR=.T..

  IF (LSLAG) THEN
    IF(LVERCOR)THEN
      CALL GPVCRS(NPROMVC,KST,KEND,NFLEVG,PRE9F,PRE9,ZVCRS9)
      PVCRSSA9F(1:NPROMVC,1:NFLEVG)=ZVCRS9(1:NPROMVC,1:NFLEVG,YYTVC%M_VCRSSAF)
      PGMV(1:NPROMVC,1:NFLEVG,YT9%MVCASRS)=ZVCRS9(1:NPROMVC,1:NFLEVG,YYTVC%M_VCASRSF)
    ELSE
      ZVCRS9(1:NPROMVC,1:NFLEVG,YYTVC%M_VCRSSAF)=1.0_JPRB
      ZVCRS9(1:NPROMVC,0:NFLEVG,YYTVC%M_VCRSSAH)=1.0_JPRB
      ZVCRS9(1:NPROMVC,1:NFLEVG,YYTVC%M_VCASRSF)=1.0_JPRB
      ZVCRS9(1:NPROMVC,0:NFLEVG,YYTVC%M_VCASRSH)=1.0_JPRB
      PVCRSSA9F(1:NPROMVC,1:NFLEVG)=ZVCRS9(1:NPROMVC,1:NFLEVG,YYTVC%M_VCRSSAF)
    ENDIF
  ENDIF

!*     3.2.6 COMPUTE QUANTITIES FOR NH MODEL.

  IF (LNHDYN) THEN
    CALL GNHPRE(YDGEOMETRY,NPROMA,NFLEVG,KST,KEND,PGMV(1,1,YT9%MSPD),PRE9F,&
     & PNHPRE9F,ZNHPPI9,ZRNHPPI9,ZPDEP9)
    DO JLEV=1,NFLEVG
      ZRRED9(KST:KEND,JLEV)=PRCP9(KST:KEND,JLEV,YYTRCP9%M_R)/ZNHPPI9(KST:KEND,JLEV)
    ENDDO
    CALL GNHPREH(YDGEOMETRY,NPROMA,NFLEVG,KST,KEND,PGMV(1,1,YT9%MSPD),PRE9,&
     & PXYB9(1,1,YYTXYB9%M_DELP),PXYB9(1,1,YYTXYB9%M_LNPR),ZNHPPI9,PNHPRE9F,PNHPRE9H,ZDELNHPRE9)
  ELSE
    ZRNHPPI9(1:NPROMA,1:NFLEVG)=1.0_JPRB
  ENDIF

!*     3.2.7a COMPUTES THE RADIUS "r" , THE GEOPOTENTIAL HEIGHT "gz"
!             AND THEIR GRADIENTS IF LRWSDLR=T.

  ! In this case, nothing is done in 3.2.8. 
  IF (LNHDYN.AND.LRWSDLR) THEN
    ! "r/a", "a/r" and geopotential height.
    CALL GNHDLR(YDGEOMETRY,NPROMA,NFLEVG,KST,KEND,PGMV(1,1,YT9%MT),PRCP9(1,1,YYTRCP9%M_R),ZRNHPPI9,&
     & PXYB9(1,1,YYTXYB9%M_LNPR),PXYB9(1,1,YYTXYB9%M_ALPH),YDOROG%OROG,PRDLR9,PHIH=PHI9,PHIF=PHIF9)
    IF (LSLAG) THEN
      ! PGMV(.,.,YT9%MRDLASR) required in routine LAVENT.
      PGMV(KST:KEND,1:NFLEVG,YT9%MRDLASR)=PRDLR9(KST:KEND,1:NFLEVG,JP_ASRF)
    ENDIF
  ENDIF

!*     3.2.8 COMPUTES THE GEOPOTENTIAL HEIGHT "gz" AND ITS GRADIENT.

! * "gz" at full levels and half levels.

  IF((LDLDIAB.OR.LSIMPH)) THEN
    IF(LNHDYN.AND.(.NOT.LRWSDLR)) THEN
      PHI9(KST:KEND,NFLEVG)=YDOROG%OROG(KST:KEND)
      CALL GPGEO(NPROMA,KST,KEND,NFLEVG,PHI9,PHIF9,PGMV(1,1,YT9%MT),&
       & ZRRED9,PXYB9(1,1,YYTXYB9%M_LNPR),PXYB9(1,1,YYTXYB9%M_ALPH),&
       & YDGEOMETRY%YRVERT_GEOM)  
    ELSEIF(.NOT.LNHDYN) THEN
      PHI9(KST:KEND,NFLEVG)=YDOROG%OROG(KST:KEND)
      CALL GPGEO(NPROMA,KST,KEND,NFLEVG,PHI9,PHIF9,PGMV(1,1,YT9%MT),&
       & PRCP9(1,1,YYTRCP9%M_R),PXYB9(1,1,YYTXYB9%M_LNPR),PXYB9(1,1,YYTXYB9%M_ALPH),&
       & YDGEOMETRY%YRVERT_GEOM)  
    ENDIF
  ENDIF

!*     3.2.10 COMPUTES HALF-LEVEL WINDS.

  IF (.NOT.(LVERTFE.AND.LVFE_X_TERM.AND.LVFE_Z_TERM)) THEN
    ! * same remark as for time t half-level winds.
    ZUVH9(KST:KEND,1:NFLEVG,YYTHW9%M_WWI)=PUVH0(KST:KEND,1:NFLEVG,YYTHW0%M_WWI)
    CALL GPHLUV(YDGEOMETRY%YRDIMV,NPROMA,KST,KEND,PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),ZUVH9)
  ENDIF

  LLDER=.FALSE.
  CALL GPUVS(NFLEVG,NPROMA,KST,KEND,LLDER,&
   & PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),ZUS9,ZVS9)

!*     3.2.13 COMPUTES TERM "NHX".

  ! * Currently we need it:
  !   - in the hydrostatic model if LMPA=T
  !   - in the NH model.

  ! caution: must use "R" and "pre/prehyd" at time t.
  IF (LLGPXX) THEN
    CALL GPXX(&
     ! --- INPUT -------------------------------------------------------------
     & YDGEOMETRY,NFLEVG,NPROMA,KST,KEND,ZGPHL,ZGPHM,PHI0FL,PHI0FM,&
     & PXYB9(1,1,YYTXYB9%M_LNPR),ZNHPPI0,PGMV(1,1,YT9%MT),PRCP0(1,1,YYTRCP0%M_R),&
     & PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),ZUVH9(1,0,YYTHW9%M_UH),ZUVH9(1,0,YYTHW9%M_VH),&
     ! --- OUTPUT ------------------------------------------------------------
     & PNHXT9,LDRWSDLR=LRWSDLR,PRDLR=PRDLR9)
  ELSE
    PNHXT9(KST:KEND,1:NFLEVG)=PGMV(KST:KEND,1:NFLEVG,YT9%MNHX)
  ENDIF

!*     3.2.14 COMPUTES dver.

  ! * Currently we need it:
  !   - in the hydrostatic model if LMPA=T
  !   - in the NH model.

  IF (LNHDYN) THEN
    IF (NVDVAR == 3) THEN
      ZDVER9(KST:KEND,1:NFLEVG)=PGMV(KST:KEND,1:NFLEVG,YT9%MSVD)
    ELSEIF (NVDVAR == 4) THEN
      ZDVER9(KST:KEND,1:NFLEVG)=&
       & PGMV(KST:KEND,1:NFLEVG,YT9%MSVD)-PNHXT9(KST:KEND,1:NFLEVG)
    ENDIF
  ELSE
    ! dver_hyd=-(R/Rd)*(D+X+(cv/cp)(omega/prehyd))
    !  Caution: must use R, Kap and (omega/prehyd) at time t.
    DO JLEV=1,NFLEVG
      DO JROF=KST,KEND
        ZDVER9(JROF,JLEV)=-(PRCP0(JROF,JLEV,YYTRCP0%M_R)/RD)*(PGMV(JROF,JLEV,YT9%MDIV)&
         & +PNHXT9(JROF,JLEV)+(1.0_JPRB-PRCP0(JROF,JLEV,YYTRCP0%M_KAP))*PCTY0(JROF,JLEV,YYTCTY0%M_VVEL))
      ENDDO
    ENDDO
  ENDIF

!*     3.2.16 COMPUTES term [Gw].

  ! * Currently we need it:
  !   - in the hydrostatic model in some cases (full level only).
  !   - in the NH model (full lev or half lev or both according to the option).
  !   At least, full level values are always computed.
  LLGWF9=(.NOT.LTWOTL).AND.LMPA
  LLGDWI=.FALSE.
  IF (LNHDYN.AND.LGWADV.AND.LVERTFE.AND.LVFE_GW) THEN
    ! PGDW is required (at least for SL3TL)
    CALL GPGW(YDGEOMETRY,NFLEVG,NPROMA,KST,KEND,LLGWF9,LLGDWI,&
     & POROGL,POROGM,PXYB9(1,1,YYTXYB9%M_LNPR),PXYB9(1,1,YYTXYB9%M_ALPH),ZUS9,ZVS9,&
     & PGMV(1,1,YT9%MT),ZDVER9,ZRNHPPI9,ZGWHT9,PGWFT9,&
     & LDRWSDLR=LRWSDLR,LDRWSDLR2=LRWSDLR2,PRDLR=PRDLR9,PGDW=ZGDW9)
  ELSE
    CALL GPGW(YDGEOMETRY,NFLEVG,NPROMA,KST,KEND,LLGWF9,LLGDWI,&
     & POROGL,POROGM,PXYB9(1,1,YYTXYB9%M_LNPR),PXYB9(1,1,YYTXYB9%M_ALPH),ZUS9,ZVS9,&
     & PGMV(1,1,YT9%MT),ZDVER9,ZRNHPPI9,ZGWHT9,PGWFT9,&
     & LDRWSDLR=LRWSDLR,LDRWSDLR2=LRWSDLR2,PRDLR=PRDLR9)
  ENDIF
  IF (LNHDYN.AND.LGWADV) THEN
    IF (LVERTFE.AND.LVFE_GW) THEN
      PGWT9(KST:KEND,1:NFLEVG)=PGWFT9(KST:KEND,1:NFLEVG)
    ELSE
      PGWT9(KST:KEND,1:NFLEVG)=ZGWHT9(KST:KEND,0:NFLEVG-1)
    ENDIF
  ENDIF
  IF (LNHDYN.AND.LRDBBC) THEN
    PGWS(KST:KEND)=ZGWHT9(KST:KEND,NFLEVG)
  ENDIF

ENDIF

!------------------------------------------------------------------
!      3.3         TIME t0 AND t9 CALCULATIONS FOR Phi-Gw NH MODEL
!------------------------------------------------------------------

IF (LNH_GEOGW) THEN
  CALL CPG_GPB_NHGEOGW(YDGEOMETRY,YDGMV,&
   !---------------------------------------------------------------------
   ! - INPUT .
   & KST,KEND,LDLDIAB,&
   & KIBL,YDOROG%OROG,POROGL,POROGM,ZOROGLL,ZOROGMM,ZOROGLM,&
   !---------------------------------------------------------------------
   ! - INPUT/OUTPUT .
   & PGFL,PGMV,&
   !---------------------------------------------------------------------
   ! - OUTPUT .
   & PRE0,PRE0L,PRE0M,PRE0F,PNHPRE0F,PNHPRE0H,PXYB0,&
   & PHI0,PHIF0,PHI0FL,PHI0FM,PRCP0,PCTY0,PGWFT0,PKENE0,&
   & PRT0L,PRT0M,&
   & PRE9,PRE9F,PNHPRE9F,PNHPRE9H,PXYB9,PHI9,PHIF9,PRCP9,PGWFT9,&
   & PATND,PDBBC,&
   & PNHXT0,PNHXT9,PQCHA0L,PQCHA0M)
ENDIF

!     ------------------------------------------------------------------

!*       4.    TIME DIMENSION.
!              ---------------

CALL GPINISLB(&
 & YDGEOMETRY,KST,KEND,PTE,.FALSE.,&
 & PGFL,&
 & PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),PGMV(1,1,YT9%MT),&
 & PGMV(1,1,YT9%MSPD),PGMV(1,1,YT9%MSVD),PNHXT9,&
 & PGMVS(1,YT9%MSP),&
 & PCTY0(1,1,YYTCTY0%M_VVEL),PRE0F,&
 & PGMVT1(1,1,YT1%MU),PGMVT1(1,1,YT1%MV),PGMVT1(1,1,YT1%MT),PGFLT1,&
 & PGMVT1(1,1,YT1%MSPD),PGMVT1(1,1,YT1%MSVD),PGMVT1(1,1,YT1%MNHX),&
 & PGMVT1S(1,YT1%MSP),&
 & PB2,PQICE,PQLI,PQRAIN,PQSNOW,&
 & PGWFT0=PGWFT0,PGDW0=ZGDW0,PGWS0=ZGWHT0(1,NFLEVG),&
 & PGWFT9=PGWFT0,PGDW9=ZGDW9,PGWS9=ZGWHT9(1,NFLEVG))

IF (LSLAG.AND.LVERCOR) THEN
  PB2(KST:KEND,MSLB2VCVWEI:MSLB2VCVWEI+NFLEVG-1)=0.0_JPRB
ENDIF

IF (NCURRENT_ITER == 0) THEN
  IF (LDLDIAB.OR.LSIMPH) THEN
    CALL GPPOPER('SET1TO9',YDSURF,KBL=KBL)
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       5.    TENDENCIES FOR 1D MODEL.
!              ------------------------

! Add large scale forcing for SCUM (Single Column Unified Model)
! - incrementation of PATND for GMV variables.
! - fills ZATND_Q for humidity.

IF (LSFORC) THEN
  IF (NCURRENT_ITER > 0 .AND. LPC_FULL) THEN
    ! this call to CP_FORCING has not been well checked for the corrector step,
    !  but the corrector step cannot work for GFL variables.
    CALL ABOR1('CPG_GP: part 5')
  ENDIF

  CALL CP_FORCING(YDGEOMETRY,KST,KEND,PDT,PRE0,PGFL(1,1,YFORC(1)%MP),&
   & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),&
   & PGMV(1,1,YT0%MT),PGFL(1,1,YQ%MP),&
   & PATND,ZATND_Q,PGFLT1(1,1,YQ%MP),YDDDH)
ENDIF

!     ------------------------------------------------------------------

!*       6.    STORE T9 ARRAYS FOR NH TRAJECTORY.
!              ----------------------------------

IF (LNHDYN.AND.LTRAJNH) THEN
  INHFIELDS=NG3NH95*NFLEVG+1
  CALL WRNHTRAJM(YDGEOMETRY,NSTEP,KST,KEND,KSTGLO,INHFIELDS,&
   & PGMV(1,1,YT0%MSPD),PGMV(1,1,YT9%MSVD),&
   & PGMV(1,1,YT9%MDIV),PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),PGMV(1,1,YT9%MT),&
   & PGMVS(1,YT9%MSP))  
ENDIF

!     ------------------------------------------------------------------

!*       7.    INITIALZE SL DDH TENDENCY ARRAYS.
!              ----------------------------------

IF (LRSLDDH.AND.LSLAG) THEN

  IF (LTWOTL) THEN
    PGMVTNDSL(KST:KEND,1:NFLEVG,MSLDDH_U)=-PGMV(KST:KEND,1:NFLEVG,YT0%MU)
    PGMVTNDSL(KST:KEND,1:NFLEVG,MSLDDH_V)=-PGMV(KST:KEND,1:NFLEVG,YT0%MV)
    IF (NFTHER > 0) PGMVTNDSL(KST:KEND,1:NFLEVG,MSLDDH_T)=&
      & -PGMV(KST:KEND,1:NFLEVG,YT0%MT)
    IF (LNHDYN)THEN
      PGMVTNDSL(KST:KEND,1:NFLEVG,MSLDDH_PD)=-PGMV(KST:KEND,1:NFLEVG,YT0%MSPD)
      PGMVTNDSL(KST:KEND,1:NFLEVG,MSLDDH_VD)=-PGMV(KST:KEND,1:NFLEVG,YT0%MSVD)
      IF (LNHX) PGMVTNDSL(KST:KEND,1:NFLEVG,MSLDDH_NHX)=-PNHXT0(KST:KEND,1:NFLEVG)
    ENDIF
    DO JGFL=1,NUMFLDS
      IF (YCOMP(JGFL)%LADV) THEN
        PGFLTNDSL(KST:KEND,1:NFLEVG,JGFL)=-PGFL(KST:KEND,1:NFLEVG,YCOMP(JGFL)%MP)
      ENDIF    
    ENDDO
  ELSE
    PGMVTNDSL(KST:KEND,1:NFLEVG,MSLDDH_U)=-PGMV(KST:KEND,1:NFLEVG,YT9%MU)
    PGMVTNDSL(KST:KEND,1:NFLEVG,MSLDDH_V)=-PGMV(KST:KEND,1:NFLEVG,YT9%MV)
    IF (NFTHER > 0) PGMVTNDSL(KST:KEND,1:NFLEVG,MSLDDH_T)=&
      & -PGMV(KST:KEND,1:NFLEVG,YT9%MT)
    IF (LNHDYN)THEN
      PGMVTNDSL(KST:KEND,1:NFLEVG,MSLDDH_PD)=-PGMV(KST:KEND,1:NFLEVG,YT9%MSPD)
      PGMVTNDSL(KST:KEND,1:NFLEVG,MSLDDH_VD)=-PGMV(KST:KEND,1:NFLEVG,YT9%MSVD)
      IF (LNHX) PGMVTNDSL(KST:KEND,1:NFLEVG,MSLDDH_NHX)=-PNHXT9(KST:KEND,1:NFLEVG)
    ENDIF
    DO JGFL=1,NUMFLDS
      IF (YCOMP(JGFL)%LADV) THEN
        PGFLTNDSL(KST:KEND,1:NFLEVG,JGFL)=-PGFL(KST:KEND,1:NFLEVG,YCOMP(JGFL)%MP9)
      ENDIF
    ENDDO
  ENDIF

ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CPG_GP',1,ZHOOK_HANDLE)
END SUBROUTINE CPG_GP
