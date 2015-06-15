#ifdef RS6K
@PROCESS NOCHECK
#endif
SUBROUTINE CPG(YDGMV,YDSURF,&
 !---------------------------------------------------------------------
 ! - INPUT .
 & LDCONFX,LD_DFISTEP,LDRETCFOU,LDWRTCFOU0,LDFSTEP,LDRESET,LDDIAB,LDSLPHY,LDUSEPB1,&
 & KGPCOMP,KSTGLO,YDGSGEOM,YDCSGEOM,YDOROG, &
 & PDT,PDTPHY,PTE,PBETADT,YDSL,PGFLSLP,PSAVTEND,PGMVTNDHD_DDH,PGFLTNDHD_DDH,PGPSDT2D,PSD_PF, &
 !---------------------------------------------------------------------
 ! - INPUT/OUTPUT .
 & PGMV,PGMVS,PGFL,PGFLPC,PGFLPT, &
 & PSP_SB,PSP_SG,PSP_RR,PSD_VF,PSD_VP,PSD_VV,PSD_VH,PSD_VA,PSD_VC, &
 & PSD_VD,PSD_SFL,PSD_SFO,PSD_XA,PSD_DI, &
 & PEMTD,PEMTU,PTRSW,PRMOON,PGMVTNDSI_DDH, &
 & PGDEOSI,PGUEOSI,PGMU0,PGMU0_MIN,PGMU0_MAX, &
 & PGDEOTI,PGDEOTI2,PGUEOTI,PGUEOTI2,PGEOLT,PGEOXT, &
 & PGRPROX,PGMIXP,PGFLUXC,PGRSURF, &
 !---------------------------------------------------------------------
 ! - OUTPUT .
 & KSETTLOFF,PB1,PB2,PGMVT1,PGMVT1S,PGFLT1,PEXTRA, &
 & PGMVTNDSL_DDH,PGFLTNDSL_DDH,PTRAJ_PHYS,PTRAJ_SLAG)

!**** *CPG* - Grid point calculations.

!     Purpose.
!     --------
!           Grid point calculations.

!**   Interface.
!     ----------
!        *CALL* *CPG(...)*

!        Explicit arguments :
!        --------------------

!     INPUT:
!     ------
!        LDCONFX      : T if this call to CPG is done only to do some diagnostics like CFU,XFU
!                       (LDCONFX=T <==> former CDCONF='X')
!        LD_DFISTEP      : 'D' -> DFI computations
!        LDRETCFOU    : .T. -> CPPFTTCINV is called under MF_PHYS.
!        LDWRTCFOU0   : .T. -> CPPFTTCDIR is called under MF_PHYS.
!        LDFSTEP      : .T. if first step.
!        LDRESET      : .T. if we reset Tn, Tx, HUn, HUx calculation (cpxfu)
!        LDDIAB       : .T. if complete physics is activated.
!        LDSLPHY      : .T. if ECMWF split physics.
!        LDUSEPB1     : .T. if updating PB1
!        KGPCOMP      : total number of grid points:
!                       ndglg*ndlon in global / ndguxg*ndlon in LAM
!                       used for model computations.
!        KSTGLO       : global offset.
!        YDGSGEOM     : grid point geometry.
!        YDCSGEOM     : transformed sphere definition.
!        YDOROG       : grid point orography.
!        PDT          : For a leap-frog scheme (three time level scheme):
!                       'dt' at the first time-step, '2 dt' otherwise.
!                       For a 2TL SL scheme: timestep 'dt'.
!        PDTPHY       : timestep used in the physics.
!        PTE          : 1. or 0. according to different configurations.
!        PBETADT      : BETADT or 0. according to different configurations.
!        YDSL         : SL_STRUCT definition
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
!      Philippe Courtier  *DMN*
!      Original : 90-03-19

! Modifications
! -------------
!   Modified 03-2002  J.Vivoda : PC schemes for NH dynamics (LPC_XXXX keys)
!   Modified 10-2002  C.Moussy : Allocation under the key LTENC
!   Modified 30-09-02  P.Smolikova : variable d4 in NH
!   Modified 12-10-2002 J.Masek: PC bugfix, removed YOMPONG
!   Modified 08-2002 C. Smith : use "w" as prognostic variable in the
!    semi-lag advection of vertical divergence in the NH model.
!   Modified 31-01-03  P.Smolikova : variable d4 in 2tl PC NH
!   Modified 2003-02-16 J. Hague - Single Parallel Loop Option
!   Modified 2003-03-16 M.Hamrud - Revised data flow (GFL)
!   Modified 2003-07-16 C. Fischer - gppaux goes into gmv and pb2aux
!   Modified 2003-08-25 F. Vana - SL diffusion
!   Modified 2003-08    P. Smolikova - option LRDBBC
!   Modified 2003-10-06 Y. Bouteloup - modifications for SCM extraction
!    (call mf_phys)
!   Modified 2003-10-17 M. Tudor - YCPF and YSPF from GFL
!   Modified 2003-10-31 M. Tudor - GFLPT and call cpg_pt
!   01-Oct-2003 M. Hamrud  CY28 Cleaning
!   2003-11-25 M. Hortal - include extra-fields coming from the dynamics
!   12-Dec-2003 F. Vinit   new input for cpg_dia: output of APLPAR: 
!                          PALB, PGZ0, PGZ0H.
!   12-Jan-2004 K. YESSAD  remove ZSPT0.., ZZSPT9.., use GMVS instead.
!   09-Jun-2004 J. Masek   NH cleaning (LPC_NOTR, LFULLIMP)
!   01-Jul-2004 K. Yessad  Make clearer the tests for PC scheme.
!   06-Jul-2004 K. Yessad  Pointers of PTRGPPC are now computed in SUDIM2.
!   26-Mar-2004 Y. Bouteloup  Introduction of MTS radiance
!   28-Oct-2004 A. Trojakova phasing CY29 
!   20-Feb-2005 J. Vivoda  3TL PC Eulerian scheme, GWADV scheme for PC_FULL 
!   2004-11-19 Y. Seity - new argument for AROME physics. W computation.
!   12-Jan-2005 K. Yessad: GNHPDVD replaced by GP./GNH. routines in CPG_GP.
!   22-Nov-2005 D.Salmond & M.Hortal  Mods for coarser/finer physics
!   28-Sep-2005 Y. Seity : add YEXT to mf_phys and cpg_pt
!   05-APR-2006 T. Kovacic: added ZGPAR in CPG_DIA
!   07-Mar-2006 R. Zaaboul: new arguments for MF_PHYS (IBL,IGPCOMP) for 
!                           ARO_GROUND_PARAM
!   05-Oct-2005 A. Alias : ZDRNSHF added (JF Royer)
!   25-Jan-2006 F. Bouyssel: New ZFPEVPL/N Remove ZFPEVPP,ZFADVP,ZFHMLTS,ZFHEVPP
!   01-Jun-2006 B. Sass:  New pseudo-prognostic field YQVA in GFL.
!   08-Jun-2006 F. Vana two new arguments to CPG_DYN
!   06-03-2006  A. Alias : YSDSAT and YCVV fields added in MF_PHYS (JF GUEREMY)
!   04-Oct-2006 M. Bellus : added YDAL, YDOM, YUEN, YUAL, YUOM and
!                           YUNEBH (for L.Gerard's MAC scheme)
!   01-Jul-2006 M.Hamrud : Revised surface fields
!   24-Feb-2007 R. Brozkova: autoconversion and prec. evaporation fluxes split
!                            to resolved and convective contributions.
!   04-Apr-2007 M.Janousek: OMP bf.
!   10-Apr-2007 S.Ivatek-S: NEC Intialisation size of ZGPAR and ZGPNH 
!   13-Apr-2007 S.Ivatek-S: Bf. initalisation of ZVMX
!   17-Apr-2007 S.Ivatek-S: Over dimensioning of ZGPAR to NGPAR+1 and ZGPNH to 
!                           NFGPNH+1, boundary checking problem if NGPAR=0 bf
!   31-May-2007 T.Kovacic:  ZFCQRNG, ZFCQSNG, ZFEPFP, ZFCMPCQ, ZFCMPSN, ZFCMPSL
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!   18-Dec-2007 Y.Seity  :  add Hail (YH GFL) for AROME  
!    4-Mar-2008 Y. Seity : Cleaning IR and WV similated sat pictures
!                            (replaced by Fullpos Calculations)
!   K. Yessad (Sep 2008): prune enhanced diffusion (lfrein).
!   18-Nov-2008 R.Brozkova: OpenMP bugfix 
!   K. Yessad (Dec 2008): remove dummy CDLOCK + cleanings
!   18-May-2009 S. Riette : mean cls wind added 
!   F. Vana  15-Oct-2009: NSPLTHOI option
!   15-October-2009 Y. Bouteloup : Store radiative cloud water and ice in GFL (YIRAD and YLRAD)
!   K. Yessad (Nov 2009): cleanings, DT/Dt now pre-computed in CPG_GP.
!   K. Yessad (Nov 2009): prune lpc_old.
!   24-Feb-2010 S. Riette : max gust avec NXGSTPERIOD seconds
!   11-Mai-2010 F. Bouyssel : RINDX, RINDY in argument
!   L. Bengtsson-Sedlar & F. Vana  18-Feb-2011 : CA arrays for MF physics
!   K. Yessad (Jan 2011): introduce INTDYN_MOD structures + cleanings.
!   F. Vana  21-Feb-2011: horiz. turbulence, N[x]LAG=4, diffus. on phys. tend.
!   G.Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!   G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived type TGSGEOM
!   2011-09-07, J.M. Piriou and E. Bazile: open/close output LFA files for 1D model MUSC (LMUSCLFA).
!   K. Yessad (Fev 2012): various modifications.
!   R. El Khatib 16-Mar-2012 Automatic allocations + cleanings
!   F. Bouttier  Jul 2012: pass stochastic physics pattern ZGPSDT2D
!   M. Ahlgrimm  31-Oct-2011 add rain, snow and PEXTRA to DDH output
!   T. Wilhelmsson 29-Mar-2012 Remove LCPG_SPLIT option and move OpenMP loop to CPG_DRV
!   F. Vana  28-Nov-2013 : Redesigned trajectory handling.
!   M. Diamantakis Dec 2013: add KSETTLOFF - may be used when LSETTLSVF=T
!   M. Ahlgrimm Apr 2014: Add lake variables and precip fraction to DDH output
!   T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!   2013-11, J. Masek: Passing intermittency arrays for ACRANEB2.
!   K. Yessad (July 2014): Move some variables.
!   O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
! End Modifications
!-------------------------------------------------------------------------------

USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE YOMGMV   , ONLY : TGMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDIMF  , ONLY : YRDIMF
USE YOMSLPHY , ONLY : YRSLPHY
USE YOMCT0   , ONLY : LSLAG
USE YOMDYN   , ONLY : YRDYN
USE YOMDYNA  , ONLY : LSLDIA, LPC_FULL, LPC_CHEAP
USE YOMGEM   , ONLY : YRGEM
USE YOMCSGEOM, ONLY : TCSGEOM
USE YOMGSGEOM, ONLY : TGSGEOM
USE YOMOROG  , ONLY : TOROG
USE YOMMP    , ONLY : YRMP
USE YOM_YGFL , ONLY : YGFL
USE YOMPHY   , ONLY : YRPHY
USE YOMSIMPHL, ONLY : YRSIMPHL
USE YOMDPHY  , ONLY : YRDPHY
USE YOMLDDH  , ONLY : YRLDDH
USE YOMMDDH  , ONLY : YRMDDH
USE YOMXFU   , ONLY : YRXFU
USE PTRSLB1  , ONLY : YRPTRSLB1
USE PTRSLB2  , ONLY : YRPTRSLB2
USE YOMPARAR , ONLY : YRPARAR
USE YOMCOAPHY, ONLY : YRCOAPHY
USE PAR_RDLR , ONLY : JP_DIMR9 ,JP_DIMR0
USE YOE_CUCONVCA, ONLY : YRECUCONVCA
USE INTDYN_MOD,ONLY : YYTVC0   ,YYTTND   ,YYTHW0   ,YYTCTY0  , &
 & YYTRCP0  ,YYTRCP9  ,YYTXYB0_PHY,YYTXYB9_PHY,YYTXYB0  ,YYTXYB9
USE EINT_MOD , ONLY : SL_STRUCT
USE YOMSPSDT , ONLY : YGPSDT
USE YOMTRAJ  , ONLY : TRAJ_PHYS_TYPE, TRAJ_SLAG_TYPE

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TGMV) , INTENT(INOUT) :: YDGMV
TYPE(TSURF), INTENT(INOUT) :: YDSURF
LOGICAL           ,INTENT(IN)    :: LDCONFX
LOGICAL           ,INTENT(IN)    :: LD_DFISTEP
LOGICAL           ,INTENT(IN)    :: LDRETCFOU
LOGICAL           ,INTENT(IN)    :: LDWRTCFOU0
LOGICAL           ,INTENT(IN)    :: LDFSTEP
LOGICAL           ,INTENT(IN)    :: LDRESET
LOGICAL           ,INTENT(IN)    :: LDDIAB
LOGICAL           ,INTENT(IN)    :: LDSLPHY
LOGICAL           ,INTENT(IN)    :: LDUSEPB1
INTEGER(KIND=JPIM),INTENT(IN)    :: KGPCOMP
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTGLO
INTEGER(KIND=JPIM),INTENT(OUT)   :: KSETTLOFF(YRDIMV%NFLEVG)
TYPE(TGSGEOM)     ,INTENT(IN)    :: YDGSGEOM
TYPE(TCSGEOM)     ,INTENT(IN)    :: YDCSGEOM
TYPE(TOROG)       ,INTENT(IN)    :: YDOROG
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDT
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDTPHY
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTE
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBETADT
TYPE(SL_STRUCT),   INTENT(IN)    :: YDSL
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLSLP(YRDIM%NPROMA,YRDIMV%NFLEVG,YGFL%NDIMSLP)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSAVTEND(YRDIM%NPROMA,YRDIMV%NFLEVG,YRSLPHY%NVTEND)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGMVTNDHD_DDH(YRDIM%NPROMA,YRDIMV%NFLEVG,2+YRDIMF%NFTHER)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLTNDHD_DDH(YRDIM%NPROMA,YRDIMV%NFLEVG,1)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGPSDT2D(YRDIM%NPROMA,YGPSDT%NG2D)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_PF(YRDIM%NPROMA,YDSURF%YSD_PFD%NLEVS,YDSURF%YSD_PFD%NDIM) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV(YRDIM%NPROMA,YRDIMV%NFLEVG,YDGMV%NDIMGMV)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVS(YRDIM%NPROMA,YDGMV%NDIMGMVS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFL(YRDIM%NPROMA,YRDIMV%NFLEVG,YGFL%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLPC(YRDIM%NPROMA,YRDIMV%NFLEVG,YGFL%NDIMPC)
REAL(KIND=JPRB),   INTENT(INOUT) :: PGFLPT(YRDIM%NPROMA,YRDIMV%NFLEVG,YGFL%NDIMPT)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSP_SB(YRDIM%NPROMA,YDSURF%YSP_SBD%NLEVS,YDSURF%YSP_SBD%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSP_SG(YRDIM%NPROMA,YDSURF%YSP_SGD%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSP_RR(YRDIM%NPROMA,YDSURF%YSP_RRD%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_VF(YRDIM%NPROMA,YDSURF%YSD_VFD%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_VP(YRDIM%NPROMA,YDSURF%YSD_VPD%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_VV(YRDIM%NPROMA,YDSURF%YSD_VVD%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_VH(YRDIM%NPROMA,YDSURF%YSD_VHD%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_VA(YRDIM%NPROMA,YDSURF%YSD_VAD%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_VC(YRDIM%NPROMA,YDSURF%YSD_VCD%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_VD(YRDIM%NPROMA,YDSURF%YSD_VDD%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_SFL(YRDIM%NPROMA,YDSURF%YSD_SFLD%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_SFO(YRDIM%NPROMA,YDSURF%YSD_SFOD%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_XA(YRDIM%NPROMA,YDSURF%YSD_XAD%NLEVS,YDSURF%YSD_XAD%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_DI(YRDIM%NPROMA,YDSURF%YSD_DID%NLEVS,YDSURF%YSD_DID%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PEMTD(YRDIM%NPROMA,1:YRDIMV%NFLEVG+1)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PEMTU(YRDIM%NPROMA,1:YRDIMV%NFLEVG+1)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTRSW(YRDIM%NPROMA,1:YRDIMV%NFLEVG+1)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRMOON(YRDIM%NPROMA)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVTNDSI_DDH(YRDIM%NPROMA,YRDIMV%NFLEVG,YRMDDH%NDIMSIGMV)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGDEOSI(YRDIM%NPROMM,0:YRDIMV%NFLEVG,2)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGUEOSI(YRDIM%NPROMM,0:YRDIMV%NFLEVG,2)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMU0(YRDIM%NPROMM,YRPHY%NSORAYFR)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMU0_MIN(YRDIM%NPROMM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMU0_MAX(YRDIM%NPROMM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGDEOTI(YRDIM%NPROMM,0:YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGDEOTI2(YRDIM%NPROMM,0:YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGUEOTI(YRDIM%NPROMM,0:YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGUEOTI2(YRDIM%NPROMM,0:YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGEOLT(YRDIM%NPROMM,YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGEOXT(YRDIM%NPROMM,YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGRPROX(YRDIM%NPROMM,0:YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMIXP(YRDIM%NPROMM,0:YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLUXC(YRDIM%NPROMM,0:YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGRSURF(YRDIM%NPROMM)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PB1(YDSL%NASLB1,YRPTRSLB1%NFLDSLB1)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PB2(YRDIM%NPROMA,YRPTRSLB2%NFLDSLB2)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGMVT1(YRDIM%NPROMA,YRDIMV%NFLEVG,YDGMV%YT1%NDIM)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGMVT1S(YRDIM%NPROMA,YDGMV%YT1%NDIMS)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGFLT1(YRDIM%NPROMA,YRDIMV%NFLEVG,YGFL%NDIM1)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PEXTRA(YRDIM%NPROMA,YRDIMV%NFLEVG,YRDPHY%NVEXTRDYN)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGMVTNDSL_DDH(YRDIM%NPROMA,YRDIMV%NFLEVG,2+YRDIMF%NFTHER)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGFLTNDSL_DDH(YRDIM%NPROMA,YRDIMV%NFLEVG,YGFL%NUMFLDS)
TYPE (TRAJ_PHYS_TYPE), INTENT(INOUT) :: PTRAJ_PHYS
TYPE (TRAJ_SLAG_TYPE), INTENT(INOUT) :: PTRAJ_SLAG
!     ------------------------------------------------------------------
! - semi-reduced derivatives of orography.
REAL(KIND=JPRB) :: ZOROGL(YRDIM%NPROMA)                    ! cf. POROGL in CPG_GP
REAL(KIND=JPRB) :: ZOROGM(YRDIM%NPROMA)                    ! cf. POROGM in CPG_GP
! - other auxiliary quantities at time 0.
REAL(KIND=JPRB) :: ZPRE0(YRDIM%NPROMA,0:YRDIMV%NFLEVG)            ! cf. PRE0 in CPG_GP
REAL(KIND=JPRB) :: ZPRE0F(YRDIM%NPROMA,YRDIMV%NFLEVG)             ! cf. PRE0F in CPG_GP
REAL(KIND=JPRB) :: ZPRE0L(YRDIM%NPROMA)                    ! cf. PRE0L in CPG_GP
REAL(KIND=JPRB) :: ZPRE0M(YRDIM%NPROMA)                    ! cf. PRE0M in CPG_GP
REAL(KIND=JPRB) :: ZNHPRE0F(YRDIM%NPROMNH,YRDIMV%NFLEVG)          ! cf. PNHPRE0F in CPG_GP
REAL(KIND=JPRB) :: ZNHPRE0H(YRDIM%NPROMNH,0:YRDIMV%NFLEVG)        ! cf. PNHPRE0H in CPG_GP
REAL(KIND=JPRB) :: ZPRE0_PHY(YRDIM%NPROMA,0:YRDIMV%NFLEVG)        ! true pressure for physics (/= ZPRE0 in NH, = in H)
REAL(KIND=JPRB) :: ZPRE0F_PHY(YRDIM%NPROMA,YRDIMV%NFLEVG)         ! true pressure for physics (/= ZPRE0F in NH, = in H)
REAL(KIND=JPRB) :: ZRT0L(YRDIM%NPROMA,YRDIMV%NFLEVG)              ! cf. PRT0L in CPG_GP
REAL(KIND=JPRB) :: ZRT0M(YRDIM%NPROMA,YRDIMV%NFLEVG)              ! cf. PRT0M in CPG_GP
REAL(KIND=JPRB) :: ZXYB0(YRDIM%NPROMA,YRDIMV%NFLEVG,YYTXYB0%NDIM) ! cf. PXYB0 in CPG_GP
REAL(KIND=JPRB) :: ZUVH0(YRDIM%NPROMA,0:YRDIMV%NFLEVG,YYTHW0%NDIM)! cf. PUVH0 in CPG_GP
REAL(KIND=JPRB) :: ZRCP0(YRDIM%NPROMA,YRDIMV%NFLEVG,YYTRCP0%NDIM) ! cf. PRCP0 in CPG_GP
REAL(KIND=JPRB) :: ZPHI0(YRDIM%NPROMA,0:YRDIMV%NFLEVG)            ! cf. PHI0 in CPG_GP
REAL(KIND=JPRB) :: ZPHIF0(YRDIM%NPROMA,YRDIMV%NFLEVG)             ! cf. PHIF0 in CPG_GP
REAL(KIND=JPRB) :: ZPHI0FL(YRDIM%NPROMA,YRDIMV%NFLEVG)            ! cf. PHI0FL in CPG_GP
REAL(KIND=JPRB) :: ZPHI0FM(YRDIM%NPROMA,YRDIMV%NFLEVG)            ! cf. PHI0FM in CPG_GP
REAL(KIND=JPRB) :: ZCTY0(YRDIM%NPROMA,0:YRDIMV%NFLEVG,YYTCTY0%NDIM) ! cf. PCTY0 in CPG_GP
REAL(KIND=JPRB) :: ZGWFT0(YRDIM%NPROMA,YRDIMV%NFLEVG)             ! cf. PGWFT0 in CPG_GP
REAL(KIND=JPRB) :: ZKENE0(YRDIM%NPROMA,YRDIMV%NFLEVG)             ! cf. PKENE0 in CPG_GP
REAL(KIND=JPRB) :: ZVCRS0(YRDIM%NPROMVC,0:YRDIMV%NFLEVG,YYTVC0%NDIM) ! arrays for LVERCOR=T at time t
REAL(KIND=JPRB) :: ZVCW0F(YRDIM%NPROMVC,YRDIMV%NFLEVG)            ! cf. PVCW0F in CPG_GP
REAL(KIND=JPRB) :: ZWDLW0F(YRDIM%NPROMDLW,YRDIMV%NFLEVG)          ! cf. PWDLW0F in CPG_GP
REAL(KIND=JPRB) :: ZRDLR0(YRDIM%NPROMDLR,0:YRDIMV%NFLEVG,JP_DIMR0)
REAL(KIND=JPRB) :: ZRDLR9(YRDIM%NPROMDLR,0:YRDIMV%NFLEVG,JP_DIMR9)
REAL(KIND=JPRB) :: ZW0_PHY(YRDIM%NPROMM,YRDIMV%NFLEVG)            ! for 3Dturb or AROME
REAL(KIND=JPRB) :: ZW0L_PHY(YRDIM%NPROMM,YRDIMV%NFLEVG)           ! for 3Dturb
REAL(KIND=JPRB) :: ZW0M_PHY(YRDIM%NPROMM,YRDIMV%NFLEVG)           ! for 3Dturb
REAL(KIND=JPRB) :: ZNHX0(YRDIM%NPROMA,YRDIMV%NFLEVG)              ! cf. PNHXT0 in CPG_GP
REAL(KIND=JPRB) :: ZQCHA0L(YRDIM%NPROMNH,YRDIMV%NFLEVG)           ! cf. PQCHA0L in CPG_GP
REAL(KIND=JPRB) :: ZQCHA0M(YRDIM%NPROMNH,YRDIMV%NFLEVG)           ! cf. PQCHA0M in CPG_GP
REAL(KIND=JPRB) :: ZDBBC(YRDIM%NPROMNH)                    ! cf. PDBBC in CPG_GP
REAL(KIND=JPRB) :: ZRDPHI(YRDIM%NPROMNH,YRDIMV%NFLEVG)            ! cf. PRDPHI in CPG_GP
REAL(KIND=JPRB) :: ZGWT0(YRDIM%NPROMNH,YRDIMV%NFLEVG)             ! cf. PGWT0 in CPG_GP
REAL(KIND=JPRB) :: ZGWS(YRDIM%NPROMNH)                     ! cf. PGWS in CPG_GP
REAL(KIND=JPRB) :: ZGWFL(YRDIM%NPROMNH,YRDIMV%NFLEVG)             ! cf. PGWFL in CPG_GP
REAL(KIND=JPRB) :: ZGWFM(YRDIM%NPROMNH,YRDIMV%NFLEVG)             ! cf. PGWFM in CPG_GP
REAL(KIND=JPRB) :: ZPREHYD0F_PHY(YRDIM%NPROMM,YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZPREHYD0_PHY(YRDIM%NPROMM,0:YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZXYB0_PHY(YRDIM%NPROMM,YRDIMV%NFLEVG,YYTXYB0_PHY%NDIM)
! - adiabatic Lagrangian tendencies
REAL(KIND=JPRB) :: ZATND(YRDIM%NPROMA,YRDIMV%NFLEVG,YYTTND%NDIM)
! - miscellaneous NPROMA-dimensioned arrays.
REAL(KIND=JPRB) :: ZKOZO(YRDIM%NPROMA,YRDIMV%NFLEVG*YRDPHY%NVCLIS+1)     ! cf. PKOZO in CPG_GP
REAL(KIND=JPRB) :: ZNEB(YRDIM%NPROMA,YRDIMV%NFLEVG)               ! cf. PNEB in MF_PHYS
REAL(KIND=JPRB) :: ZQLI(YRDIM%NPROMA,YRDIMV%NFLEVG)               ! cf. PQLI in CPG_GP
REAL(KIND=JPRB) :: ZQICE(YRDIM%NPROMA,YRDIMV%NFLEVG)              ! cf. PQICE in CPG_GP
REAL(KIND=JPRB) :: ZQRAIN(YRDIM%NPROMA,YRDIMV%NFLEVG)             ! cf. PQRAIN in CPG_GP
REAL(KIND=JPRB) :: ZQSNOW(YRDIM%NPROMA,YRDIMV%NFLEVG)             ! cf. PQSNOW in CPG_GP
REAL(KIND=JPRB) :: ZRH(YRDIM%NPROMA,YRDIMV%NFLEVG)                ! cf. PRH in MF_PHYS
REAL(KIND=JPRB) :: ZQS(YRDIM%NPROMA)                       ! cf. PQS in MF_PHYS
REAL(KIND=JPRB) :: ZQSOL(YRDIM%NPROMA)                     ! cf. PQSOL in MF_PHYS
REAL(KIND=JPRB) :: ZDHSF(YRDIM%NPROMA)                     ! cf. PDHSF in CPG_DIA
REAL(KIND=JPRB) :: ZDHCV(YRDIM%NPROMA,0:YRDIMV%NFLEVG,YRMDDH%NDHCVSUN)   ! cf. PDHCV in CPG_DIA
REAL(KIND=JPRB) :: ZCLCT(YRDIM%NPROMA)                     ! cf. PCLCT in MF_PHYS

! - quantities for physics (with dimension NPROMM, to be gathered in bigger structures later).
REAL(KIND=JPRB) :: ZDIFCQ(YRDIM%NPROMM,0:YRDIMV%NFLEVG)           ! cf. PDIFCQ in MF_PHYS
REAL(KIND=JPRB) :: ZDIFCQL(YRDIM%NPROMM,0:YRDIMV%NFLEVG)          ! cf. PDIFCQL in MF_PHYS
REAL(KIND=JPRB) :: ZDIFCQN(YRDIM%NPROMM,0:YRDIMV%NFLEVG)          ! cf. PDIFCQN in MF_PHYS
REAL(KIND=JPRB) :: ZDIFCS(YRDIM%NPROMM,0:YRDIMV%NFLEVG)           ! cf. PDIFCS in MF_PHYS
REAL(KIND=JPRB) :: ZDIFTQ(YRDIM%NPROMM,0:YRDIMV%NFLEVG)           ! cf. PDIFTQ in MF_PHYS
REAL(KIND=JPRB) :: ZDIFTQL(YRDIM%NPROMM,0:YRDIMV%NFLEVG)          ! cf. PDIFTQL in MF_PHYS
REAL(KIND=JPRB) :: ZDIFTQN(YRDIM%NPROMM,0:YRDIMV%NFLEVG)          ! cf. PDIFTQN in MF_PHYS
REAL(KIND=JPRB) :: ZDIFTS(YRDIM%NPROMM,0:YRDIMV%NFLEVG)           ! cf. PDIFTS in MF_PHYS
REAL(KIND=JPRB) :: ZFCCQL(YRDIM%NPROMM,0:YRDIMV%NFLEVG)           ! cf. PFCCQL in MF_PHYS
REAL(KIND=JPRB) :: ZFCCQN(YRDIM%NPROMM,0:YRDIMV%NFLEVG)           ! cf. PFCCQN in MF_PHYS
REAL(KIND=JPRB) :: ZFCSQL(YRDIM%NPROMM,0:YRDIMV%NFLEVG)           ! cf. PFCSQL in MF_PHYS
REAL(KIND=JPRB) :: ZFCSQN(YRDIM%NPROMM,0:YRDIMV%NFLEVG)           ! cf. PFCSQN in MF_PHYS
REAL(KIND=JPRB) :: ZFCQLNG(YRDIM%NPROMM,0:YRDIMV%NFLEVG)          ! cf. PFCQLNG in MF_PHYS
REAL(KIND=JPRB) :: ZFCQNNG(YRDIM%NPROMM,0:YRDIMV%NFLEVG)          ! cf. PFCQNNG in MF_PHYS
REAL(KIND=JPRB) :: ZFCQNG(YRDIM%NPROMM,0:YRDIMV%NFLEVG)           ! cf. PFCQNG in MF_PHYS
REAL(KIND=JPRB) :: ZFPLCL(YRDIM%NPROMM,0:YRDIMV%NFLEVG)           ! cf. PFPLCL in MF_PHYS
REAL(KIND=JPRB) :: ZFPLCN(YRDIM%NPROMM,0:YRDIMV%NFLEVG)           ! cf. PFPLCN in MF_PHYS
REAL(KIND=JPRB) :: ZFPLCG(YRDIM%NPROMM,0:YRDIMV%NFLEVG)           ! cf. PFPLCG in MF_PHYS
REAL(KIND=JPRB) :: ZFPLCH(YRDIM%NPROMM,0:YRDIMV%NFLEVG)           ! cf. PFPLCH in MF_PHYS
REAL(KIND=JPRB) :: ZFPLSL(YRDIM%NPROMM,0:YRDIMV%NFLEVG)           ! cf. PFPLSL in MF_PHYS
REAL(KIND=JPRB) :: ZFPLSN(YRDIM%NPROMM,0:YRDIMV%NFLEVG)           ! cf. PFPLSN in MF_PHYS
REAL(KIND=JPRB) :: ZFPLSG(YRDIM%NPROMM,0:YRDIMV%NFLEVG)           ! cf. PFPLSG in MF_PHYS
REAL(KIND=JPRB) :: ZFPLSH(YRDIM%NPROMM,0:YRDIMV%NFLEVG)           ! cf. PFPLSH in MF_PHYS
REAL(KIND=JPRB) :: ZFPFPSL(YRDIM%NPROMM,0:YRDIMV%NFLEVG)          ! cf. PFPFPSL in MF_PHYS.
REAL(KIND=JPRB) :: ZFPFPSN(YRDIM%NPROMM,0:YRDIMV%NFLEVG)          ! cf. PFPFPSN in MF_PHYS.
REAL(KIND=JPRB) :: ZFPFPCL(YRDIM%NPROMM,0:YRDIMV%NFLEVG)          ! cf. PFPFPCL in MF_PHYS.
REAL(KIND=JPRB) :: ZFPFPCN(YRDIM%NPROMM,0:YRDIMV%NFLEVG)          ! cf. PFPFPCN in MF_PHYS.
REAL(KIND=JPRB) :: ZFPEVPSL(YRDIM%NPROMM,0:YRDIMV%NFLEVG)         ! cf. PFPEVPSL in MF_PHYS.
REAL(KIND=JPRB) :: ZFPEVPSN(YRDIM%NPROMM,0:YRDIMV%NFLEVG)         ! cf. PFPEVPSN in MF_PHYS.
REAL(KIND=JPRB) :: ZFPEVPCL(YRDIM%NPROMM,0:YRDIMV%NFLEVG)         ! cf. PFPEVPCL in MF_PHYS.
REAL(KIND=JPRB) :: ZFPEVPCN(YRDIM%NPROMM,0:YRDIMV%NFLEVG)         ! cf. PFPEVPCN in MF_PHYS.
REAL(KIND=JPRB) :: ZFRSO(YRDIM%NPROMM,0:YRDIMV%NFLEVG,YRDPHY%NTSSG+1)    ! cf. PFRSO in MF_PHYS
REAL(KIND=JPRB) :: ZFRTH(YRDIM%NPROMM,0:YRDIMV%NFLEVG,YRDPHY%NTSSG+1)    ! cf. PFRTH in MF_PHYS
REAL(KIND=JPRB) :: ZSTRCU(YRDIM%NPROMM,0:YRDIMV%NFLEVG)           ! cf. PSTRCU in MF_PHYS
REAL(KIND=JPRB) :: ZSTRCV(YRDIM%NPROMM,0:YRDIMV%NFLEVG)           ! cf. PSTRCV in MF_PHYS
REAL(KIND=JPRB) :: ZSTRDU(YRDIM%NPROMM,0:YRDIMV%NFLEVG)           ! cf. PSTRDU in MF_PHYS
REAL(KIND=JPRB) :: ZSTRDV(YRDIM%NPROMM,0:YRDIMV%NFLEVG)           ! cf. PSTRDV in MF_PHYS
REAL(KIND=JPRB) :: ZSTRTU(YRDIM%NPROMM,0:YRDIMV%NFLEVG)           ! cf. PSTRTU in MF_PHYS
REAL(KIND=JPRB) :: ZSTRTV(YRDIM%NPROMM,0:YRDIMV%NFLEVG)           ! cf. PSTRTV in MF_PHYS
REAL(KIND=JPRB) :: ZSTRMU(YRDIM%NPROMM,0:YRDIMV%NFLEVG)           ! cf. PSTRMU in MF_PHYS
REAL(KIND=JPRB) :: ZSTRMV(YRDIM%NPROMM,0:YRDIMV%NFLEVG)           ! cf. PSTRMV in MF_PHYS
REAL(KIND=JPRB) :: ZDIFCQLC(YRDIM%NPROMM,0:YRDIMV%NFLEVG)         ! cf. PDIFCQLC in MF_PHYS
REAL(KIND=JPRB) :: ZDIFCQIC(YRDIM%NPROMM,0:YRDIMV%NFLEVG)         ! cf. PDIFCQIC in MF_PHYS
REAL(KIND=JPRB) :: ZFIMCC (YRDIM%NPROMM,0:YRDIMV%NFLEVG)          ! cf. PFIMCC in MF_PHYS
REAL(KIND=JPRB) :: ZFEDQLC(YRDIM%NPROMM,0:YRDIMV%NFLEVG)          ! cf. PFEDQLC in MF_PHYS
REAL(KIND=JPRB) :: ZFEDQIC(YRDIM%NPROMM,0:YRDIMV%NFLEVG)          ! cf. PFEDQIC in MF_PHYS
REAL(KIND=JPRB) :: ZFEDQRC(YRDIM%NPROMM,0:YRDIMV%NFLEVG)          ! cf. PFEDQRC in MF_PHYS
REAL(KIND=JPRB) :: ZFEDQSC(YRDIM%NPROMM,0:YRDIMV%NFLEVG)          ! cf. PFEDQSC in MF_PHYS
REAL(KIND=JPRB) :: ZFCNEGQLC(YRDIM%NPROMM,0:YRDIMV%NFLEVG)        ! cf. PFCNEGQLC in MF_PHYS
REAL(KIND=JPRB) :: ZFCNEGQIC(YRDIM%NPROMM,0:YRDIMV%NFLEVG)        ! cf. PFCNEGQIC in MF_PHYS
REAL(KIND=JPRB) :: ZFCNEGQRC(YRDIM%NPROMM,0:YRDIMV%NFLEVG)        ! cf. PFCNEGQRC in MF_PHYS
REAL(KIND=JPRB) :: ZFCNEGQSC(YRDIM%NPROMM,0:YRDIMV%NFLEVG)        ! cf. PFCNEGQSC in MF_PHYS
REAL(KIND=JPRB) :: ZFRMH(YRDIM%NPROMM,0:YRDIMV%NFLEVG)            ! cf. PFRMH in MF_PHYS
REAL(KIND=JPRB) :: ZFCHOZ(YRDIM%NPROMM,0:YRDIMV%NFLEVG)           ! cf. PFCHOZ in MF_PHYS
REAL(KIND=JPRB) :: ZFDIS (YRDIM%NPROMM,0:YRDIMV%NFLEVG)           ! cf. PFDIS in MF_PHYS
REAL(KIND=JPRB) :: ZFHPSL(YRDIM%NPROMM,0:YRDIMV%NFLEVG)           ! cf. PFHPSL in MF_PHYS
REAL(KIND=JPRB) :: ZFHPSN(YRDIM%NPROMM,0:YRDIMV%NFLEVG)           ! cf. PFHPSN in MF_PHYS
REAL(KIND=JPRB) :: ZFHPCL(YRDIM%NPROMM,0:YRDIMV%NFLEVG)           ! cf. PFHPCL in MF_PHYS
REAL(KIND=JPRB) :: ZFHPCN(YRDIM%NPROMM,0:YRDIMV%NFLEVG)           ! cf. PFHPCN in MF_PHYS
REAL(KIND=JPRB) :: ZFHSCL(YRDIM%NPROMM,0:YRDIMV%NFLEVG)           ! cf. PFHSCL in MF_PHYS
REAL(KIND=JPRB) :: ZFHSCN(YRDIM%NPROMM,0:YRDIMV%NFLEVG)           ! cf. PFHSCN in MF_PHYS
REAL(KIND=JPRB) :: ZFHSSL(YRDIM%NPROMM,0:YRDIMV%NFLEVG)           ! cf. PFHSSL in MF_PHYS
REAL(KIND=JPRB) :: ZFHSSN(YRDIM%NPROMM,0:YRDIMV%NFLEVG)           ! cf. PFHSSN in MF_PHYS
REAL(KIND=JPRB) :: ZFEPFP(YRDIM%NPROMM,0:YRDIMV%NFLEVG)           ! cf. PFEPFP  in MF_PHYS
REAL(KIND=JPRB) :: ZFCMPCQ(YRDIM%NPROMM,0:YRDIMV%NFLEVG)          ! cf. PFCMPCQ in MF_PHYS
REAL(KIND=JPRB) :: ZFCMPSN(YRDIM%NPROMM,0:YRDIMV%NFLEVG)          ! cf. PFCMPSN in MF_PHYS
REAL(KIND=JPRB) :: ZFCMPSL(YRDIM%NPROMM,0:YRDIMV%NFLEVG)          ! cf. PFCMPSL in MF_PHYS
REAL(KIND=JPRB) :: ZFRSOC(YRDIM%NPROMM,0:1)                ! cf. PFRSOC in MF_PHYS
REAL(KIND=JPRB) :: ZFRTHC(YRDIM%NPROMM,0:1)                ! cf. PFRTHC in MF_PHYS
REAL(KIND=JPRB) :: ZFCHSP(YRDIM%NPROMM,YDSURF%YSP_SBD%NLEVS)      ! cf. PFCHSP in MF_PHYS
REAL(KIND=JPRB) :: ZFCLL(YRDIM%NPROMM,YRDPHY%NTSSG+1)             ! cf. PFCLL in MF_PHYS
REAL(KIND=JPRB) :: ZFCLN(YRDIM%NPROMM,YRDPHY%NTSSG+1)             ! cf. PFCLN in MF_PHYS
REAL(KIND=JPRB) :: ZFCS(YRDIM%NPROMM,YRDPHY%NTSSG+1)              ! cf. PFCS in MF_PHYS
REAL(KIND=JPRB) :: ZFEVL(YRDIM%NPROMM,YRDPHY%NTSSG+1)             ! cf. PFEVL in MF_PHYS
REAL(KIND=JPRB) :: ZFEVN(YRDIM%NPROMM,YRDPHY%NTSSG+1)             ! cf. PFEVN in MF_PHYS
REAL(KIND=JPRB) :: ZFEVV(YRDIM%NPROMM)                     ! cf. PFEVV in MF_PHYS
REAL(KIND=JPRB) :: ZFLWSP(YRDIM%NPROMM)                    ! cf. PFLWSP in MF_PHYS
REAL(KIND=JPRB) :: ZFTR(YRDIM%NPROMM)                      ! cf. PFTR in MF_PHYS
REAL(KIND=JPRB) :: ZFRSODS(YRDIM%NPROMM)                   ! cf. PFRSODS in MF_PHYS
REAL(KIND=JPRB) :: ZFRSOPS(YRDIM%NPROMM)                   ! cf. PFRSOPS in MF_PHYS
REAL(KIND=JPRB) :: ZFRSDNI(YRDIM%NPROMM)                   ! cf. PFRSDNI in MF_PHYS
REAL(KIND=JPRB) :: ZFRTHDS(YRDIM%NPROMM)                   ! cf. PFRTHDS in MF_PHYS
REAL(KIND=JPRB) :: ZFONTE(YRDIM%NPROMM)                    ! cf. PFONTE in MF_PHYS
REAL(KIND=JPRB) :: ZFGEL(YRDIM%NPROMM)                     ! cf. PFGEL in MF_PHYS
REAL(KIND=JPRB) :: ZFGELS(YRDIM%NPROMM)                    ! cf. PFGELS in MF_PHYS
REAL(KIND=JPRB) :: ZALB(YRDIM%NPROMM)                      ! cf. PALB in MF_PHYS
REAL(KIND=JPRB) :: ZGZ0(YRDIM%NPROMM)                      ! cf. PGZ0 in MF_PHYS
REAL(KIND=JPRB) :: ZGZ0H(YRDIM%NPROMM)                     ! cf. PGZ0H in MF_PHYS
REAL(KIND=JPRB) :: ZRUISL(YRDIM%NPROMM)                    ! cf. PRUISL in MF_PHYS
REAL(KIND=JPRB) :: ZRUISP(YRDIM%NPROMM)                    ! cf. PRUISP in MF_PHYS
REAL(KIND=JPRB) :: ZRUISS(YRDIM%NPROMM)                    ! cf. PRUISS in MF_PHYS
REAL(KIND=JPRB) :: ZFRSOPT(YRDIM%NPROMM)                   ! cf. PFRSOPT in MF_PHYS
REAL(KIND=JPRB) :: ZFRSOLU(YRDIM%NPROMM)                   ! cf. PFRSOLU in MF_PHYS
REAL(KIND=JPRB) :: ZQCLS(YRDIM%NPROMM)                     ! cf. PQCLS in MF_PHYS
REAL(KIND=JPRB) :: ZTCLS(YRDIM%NPROMM)                     ! cf. PTCLS in MF_PHYS
REAL(KIND=JPRB) :: ZUCLS(YRDIM%NPROMM)                     ! cf. PUCLS in MF_PHYS
REAL(KIND=JPRB) :: ZVCLS(YRDIM%NPROMM)                     ! cf. PVCLS in MF_PHYS
REAL(KIND=JPRB) :: ZRHCLS(YRDIM%NPROMM)                    ! cf. PRHCLS in MF_PHYS
REAL(KIND=JPRB) :: ZCLCH(YRDIM%NPROMM)                     ! cf. PCLCH in MF_PHYS
REAL(KIND=JPRB) :: ZCLCM(YRDIM%NPROMM)                     ! cf. PCLCM in MF_PHYS
REAL(KIND=JPRB) :: ZCLCL(YRDIM%NPROMM)                     ! cf. PCLCL in MF_PHYS
REAL(KIND=JPRB) :: ZCLCC(YRDIM%NPROMM)                     ! cf. PCLCC in MF_PHYS
REAL(KIND=JPRB) :: ZCLPH(YRDIM%NPROMM)                     ! cf. PCLPH in MF_PHYS
REAL(KIND=JPRB) :: ZDRNSHF(YRDIM%NPROMM)                   ! cf. PDERNSHF in MF_PHYS
REAL(KIND=JPRB) :: ZCAPE(YRDIM%NPROMM)                     ! cf. PCAPE in MF_PHYS
REAL(KIND=JPRB) :: ZMOCON(YRDIM%NPROMM)                    ! cf. PMOCON in MF_PHYS
REAL(KIND=JPRB) :: ZUGST(YRDIM%NPROMM)                     ! cf. PUGST in MF_PHYS
REAL(KIND=JPRB) :: ZVGST(YRDIM%NPROMM)                     ! cf. PVGST in MF_PHYS
REAL(KIND=JPRB) :: ZCT(YRDIM%NPROMA)                       ! cf. PCT in MF_PHYS
REAL(KIND=JPRB) :: ZTENDU(YRDIM%NPROMM,YRDIMV%NFLEVG)             ! cf. PTENDU in MF_PHYS
REAL(KIND=JPRB) :: ZTENDV(YRDIM%NPROMM,YRDIMV%NFLEVG)             ! cf. PTENDV in MF_PHYS
REAL(KIND=JPRB) :: ZFCQRNG(YRDIM%NPROMM,0:YRDIMV%NFLEVG)          ! cf. PFCQRNG in MF_PHYS
REAL(KIND=JPRB) :: ZFCQSNG(YRDIM%NPROMM,0:YRDIMV%NFLEVG)          ! cf. PFCQSNG in MF_PHYS
REAL(KIND=JPRB) :: ZDIAGH(YRDIM%NPROMM)                    ! cf. PDIAGH in MF_Phys
! - quantities at time 9
REAL(KIND=JPRB) :: ZW9_PHY(YRDIM%NPROMM,YRDIMV%NFLEVG)            ! for AROME Physics
REAL(KIND=JPRB) :: ZPRE9_PHY(YRDIM%NPROMM9,0:YRDIMV%NFLEVG)       ! true pressure for physics (/= ZPRE9 in NH, = in H)
REAL(KIND=JPRB) :: ZPRE9F_PHY(YRDIM%NPROMM9,YRDIMV%NFLEVG)        ! true pressure for physics (/= ZPRE9F in NH, = in H)
REAL(KIND=JPRB) :: ZPREHYD9F_PHY(YRDIM%NPROMM9,YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZPREHYD9_PHY(YRDIM%NPROMM9,0:YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZXYB9_PHY(YRDIM%NPROMM9,YRDIMV%NFLEVG,YYTXYB9_PHY%NDIM)
REAL(KIND=JPRB) :: ZPRE9(YRDIM%NPROMA,0:YRDIMV%NFLEVG)            ! cf. PRE9 in CPG_GP
REAL(KIND=JPRB) :: ZPRE9F(YRDIM%NPROMA9,YRDIMV%NFLEVG)            ! cf. PRE9F in CPG_GP
REAL(KIND=JPRB) :: ZNHPRE9F(YRDIM%NPROMNH9,YRDIMV%NFLEVG)         ! cf. PNHPRE9F in CPG_GP
REAL(KIND=JPRB) :: ZNHPRE9H(YRDIM%NPROMNH9,0:YRDIMV%NFLEVG)       ! cf. PNHPRE9H in CPG_GP
REAL(KIND=JPRB) :: ZXYB9(YRDIM%NPROMA9,YRDIMV%NFLEVG,YYTXYB9%NDIM)! cf. PXYB9 in CPG_GP
REAL(KIND=JPRB) :: ZRCP9(YRDIM%NPROMA9,YRDIMV%NFLEVG,YYTRCP9%NDIM)! cf. PRCP9 in CPG_GP
REAL(KIND=JPRB) :: ZPHI9(YRDIM%NPROMA9,0:YRDIMV%NFLEVG)           ! cf. PHI9 in CPG_GP
REAL(KIND=JPRB) :: ZPHIF9(YRDIM%NPROMA9,YRDIMV%NFLEVG)            ! cf. PHIF9 in CPG_GP
REAL(KIND=JPRB) :: ZGWFT9(YRDIM%NPROMA9,YRDIMV%NFLEVG)            ! cf. PGWFT9 in CPG_GP
REAL(KIND=JPRB) :: ZGWT9(YRDIM%NPROMNH9,YRDIMV%NFLEVG)            ! cf. PGWT9 in CPG_GP
REAL(KIND=JPRB) :: ZVCRSSA9F(YRDIM%NPROMVC9,YRDIMV%NFLEVG)        ! cf. PVCRSSA9F in CPG_GP
REAL(KIND=JPRB) :: ZNHX9(YRDIM%NPROMA9,YRDIMV%NFLEVG)             ! cf. PNHXT9 in CPG_GP
! - other quantities.
REAL(KIND=JPRB) :: ZGPAR(YRDIM%NPROMM,YRPARAR%NGPAR+1)             ! cf. PGPAR in CPG_GP
REAL(KIND=JPRB) :: ZSLBUF1AU(YRDIM%NPROMA,YRPTRSLB1%NFLDSLB1)        ! local version of SLBUF1
REAL(KIND=JPRB) :: ZLSM(YRDIM%NPROMA)                      ! cf. PLSM in CPG_DYN
REAL(KIND=JPRB) :: ZTSOL(YRDIM%NPROMA)                     ! cf. PTSOL in CPG_DYN

INTEGER(KIND=JPIM) :: IDDHI(YRDIM%NPROMA)                  ! cf. KDDHI in CPG_GP

INTEGER(KIND=JPIM) :: JROF, JFLD
INTEGER(KIND=JPIM) :: IEND, IENDC, IST, ISTC
INTEGER(KIND=JPIM) :: IBL
INTEGER(KIND=JPIM) :: ICEND, ICENDE
INTEGER(KIND=JPIM) :: IGL1, IGL2, IGL3, IGL4
INTEGER(KIND=JPIM) :: IOFF
INTEGER(KIND=JPIM) :: ISLB1GFL9,ISLB1T9,ISLB1V9,ISLB1U9,ISLB1VD9

LOGICAL :: LLGET
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "cpdysldia.intfb.h"
#include "cpg_dia.intfb.h"
#include "cpg_dyn.intfb.h"
#include "cpg_end.intfb.h"
#include "cpg_gp.intfb.h"
#include "cpg_pt_ulp.intfb.h"
#include "cp_ptrslb1.intfb.h"
#include "ec_phys_lslphy.intfb.h"
#include "gpiniddh.intfb.h"
#include "mf_phys_prep.intfb.h"
#include "mf_phys.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPG',0,ZHOOK_HANDLE)
ASSOCIATE(NDIM=>YGFL%NDIM, NDIM1=>YGFL%NDIM1, NDIMPC=>YGFL%NDIMPC, &
 & NDIMPT=>YGFL%NDIMPT, NDIMSLP=>YGFL%NDIMSLP, NUMFLDS=>YGFL%NUMFLDS, &
 & NPHYINT=>YRCOAPHY%NPHYINT, &
 & NDGENL=>YRDIM%NDGENL, NPROMA=>YRDIM%NPROMA, NPROMA9=>YRDIM%NPROMA9, &
 & NPROMDLR=>YRDIM%NPROMDLR, NPROMDLW=>YRDIM%NPROMDLW, NPROMM=>YRDIM%NPROMM, &
 & NPROMM9=>YRDIM%NPROMM9, NPROMNH=>YRDIM%NPROMNH, NPROMNH9=>YRDIM%NPROMNH9, &
 & NPROMVC=>YRDIM%NPROMVC, NPROMVC9=>YRDIM%NPROMVC9, &
 & NFTHER=>YRDIMF%NFTHER, &
 & NFLEN=>YRDIMV%NFLEN, NFLEVG=>YRDIMV%NFLEVG, NFLSA=>YRDIMV%NFLSA, &
 & NTSSG=>YRDPHY%NTSSG, NVCLIS=>YRDPHY%NVCLIS, NVEXTRDYN=>YRDPHY%NVEXTRDYN, &
 & NCURRENT_ITER=>YRDYN%NCURRENT_ITER, NSITER=>YRDYN%NSITER, SLHDA=>YRDYN%SLHDA, &
 & SLHDD0=>YRDYN%SLHDD0, &
 & RCUCONVCA=>YRECUCONVCA%RCUCONVCA, RNLCONVCA=>YRECUCONVCA%RNLCONVCA, &
 & NGPTOT=>YRGEM%NGPTOT, &
 & NDIMGMV=>YDGMV%NDIMGMV, NDIMGMVS=>YDGMV%NDIMGMVS, YT0=>YDGMV%YT0, &
 & YT1=>YDGMV%YT1, &
 & LSDDH=>YRLDDH%LSDDH, &
 & NDHCVSUN=>YRMDDH%NDHCVSUN, NDIMSIGMV=>YRMDDH%NDIMSIGMV, &
 & NFRSTLOFF=>YRMP%NFRSTLOFF, &
 & MSLB1GFLP9=>YRPTRSLB1%MSLB1GFLP9, MSLB1SP9=>YRPTRSLB1%MSLB1SP9, &
 & MSLB1TP9=>YRPTRSLB1%MSLB1TP9, MSLB1UP9=>YRPTRSLB1%MSLB1UP9, &
 & MSLB1VP9=>YRPTRSLB1%MSLB1VP9, NFLDSLB1=>YRPTRSLB1%NFLDSLB1, &
 & MSLB2VVEL=>YRPTRSLB2%MSLB2VVEL, NFLDSLB2=>YRPTRSLB2%NFLDSLB2, &
 & NVTEND=>YRSLPHY%NVTEND, &
 & YSD_PFD=>YDSURF%YSD_PFD, YSD_SFLD=>YDSURF%YSD_SFLD, &
 & YSD_SFOD=>YDSURF%YSD_SFOD, YSD_VAD=>YDSURF%YSD_VAD, YSD_VCD=>YDSURF%YSD_VCD, &
 & YSD_VDD=>YDSURF%YSD_VDD, YSD_VF=>YDSURF%YSD_VF, YSD_VFD=>YDSURF%YSD_VFD, &
 & YSD_VHD=>YDSURF%YSD_VHD, YSD_VPD=>YDSURF%YSD_VPD, YSD_VVD=>YDSURF%YSD_VVD, &
 & YSD_XAD=>YDSURF%YSD_XAD, YSP_RR=>YDSURF%YSP_RR, YSP_RRD=>YDSURF%YSP_RRD, &
 & YSP_SBD=>YDSURF%YSP_SBD, YSP_SGD=>YDSURF%YSP_SGD, &
 & NMEANSTEPS=>YRXFU%NMEANSTEPS, NXGSTTS=>YRXFU%NXGSTTS, &
 & NGPAR=>YRPARAR%NGPAR, &
 & LSIMPH=>YRSIMPHL%LSIMPH, &
 & NSORAYFR=>YRPHY%NSORAYFR, LMPHYS=>YRPHY%LMPHYS)

!     ------------------------------------------------------------------

!*       3.    READ BUFFERS, COMPUTE AUXILIARY QUANTITIES.
!              -------------------------------------------

ZGPAR(:,:)=0.0_JPRB

IGL1=1
IGL2=NDGENL
IST=1
ISTC=1

IOFF=KSTGLO
IBL=(KSTGLO-1)/NPROMA+1
ICEND=MIN(NPROMA,KGPCOMP-KSTGLO+1)
ICENDE=MIN(NPROMA,NGPTOT-KSTGLO+1)
IEND=ICEND
IENDC=ICENDE

CALL CPG_GP(YDGMV,YDSURF,&
 !---------------------------------------------------------------------
 ! - INPUT .
 & LD_DFISTEP,IST,IEND,ISTC,IENDC,IBL,KSTGLO,LDFSTEP,LDDIAB,PDT,PTE, &
 & YDGSGEOM,YDCSGEOM,YDOROG, &
 !---------------------------------------------------------------------
 ! - INPUT/OUTPUT .
 & PGFL,PGMV,PGMVS, &
 & PSP_RR,PSP_SB,PSP_SG,PSD_VF,PSD_VV, &
 & PGMVTNDSL_DDH,PGFLTNDSL_DDH, &
 !---------------------------------------------------------------------
 ! - OUTPUT .
 & ZOROGL,ZOROGM, &
 & ZPRE0,ZPRE0L,ZPRE0M,ZPRE0F,ZNHPRE0F,ZNHPRE0H,ZXYB0,ZUVH0, &
 & ZPHI0,ZPHIF0,ZPHI0FL,ZPHI0FM, &
 & ZRCP0,ZCTY0,ZGWFT0,ZKENE0,ZRT0L,ZRT0M, &
 & ZVCRS0,ZVCW0F,ZWDLW0F,ZRDLR0,ZRDLR9, &
 & ZPRE9,ZPRE9F,ZNHPRE9F,ZNHPRE9H,ZXYB9, &
 & ZPHI9,ZPHIF9,ZRCP9,ZGWFT9,ZVCRSSA9F, &
 & ZGPAR,PB2,&
 & PGMVT1,PGMVT1S,PGFLT1, &
 & ZKOZO,ZQS,ZQICE,ZQLI,ZQRAIN,ZQSNOW, &
 & ZATND,ZDBBC,ZRDPHI,ZGWT0,ZGWT9,ZGWS,ZGWFL,ZGWFM,&
 & ZNHX0,ZNHX9,ZQCHA0L,ZQCHA0M,PEXTRA)

!     ------------------------------------------------------------------

!*       4.    PHYSICS + DIAGNOSTICS
!              ---------------------

! * IGL3: first DM-local lat index of the current NPROMA-packet.
IGL3=YDGSGEOM%NGPLAT(1)-NFRSTLOFF
! * IGL4: last DM-local lat index of the current NPROMA-packet.
IGL4=YDGSGEOM%NGPLAT(ICEND)-NFRSTLOFF

!     ------------------------------------------------------------------

!*       4.1    Fill ZSLBUF1AU.

IF (LDUSEPB1) THEN
  DO JFLD=1,NFLDSLB1
    DO JROF=KSTGLO,MIN(KSTGLO-1+NPROMA,KGPCOMP)
      ZSLBUF1AU(JROF-KSTGLO+1,JFLD)= 0.0_JPRB
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!*       4.2    Sets-up some quantities for DDH.
!               A subset of these quantities may be modified by the MF-physics.

IF (LSDDH.AND. NCURRENT_ITER == 0 .AND. NPHYINT == 0) THEN
  CALL GPINIDDH(IST,IEND,IDDHI,ZDHSF,ZDHCV,ZNEB,ZCLCT,KSTGLO)
ENDIF

!     ------------------------------------------------------------------
! -- need probably a test on LEPHYS here.

!*       4.3    ECMWF-PHYSICS.

!*       4.3.1   Call ECMWF unlagged physics.

! CALL EC_PHYS(...) to plug here.

!*       4.3.2   Call ECMWF split physics.

IF (LDSLPHY) THEN
  CALL EC_PHYS_LSLPHY(&
   & IST,IEND,LDFSTEP,PDTPHY, &
   & ZSLBUF1AU(1,MSLB1UP9),ZSLBUF1AU(1,MSLB1VP9), &
   & ZSLBUF1AU(1,MSLB1TP9),ZSLBUF1AU(1,MSLB1GFLP9), &
   & PSAVTEND,PGFLSLP)
ENDIF

!     ------------------------------------------------------------------

!*       4.4    MF-PHYSICS.

IF( (LMPHYS.OR.LSIMPH) .AND. (NCURRENT_ITER == 0) ) THEN  

!*       4.4.1   Call MF unlagged physics (predictor only if PC scheme).

  CALL MF_PHYS_PREP(YDGMV, &
   & IST,IEND,YDOROG%OROG, &
   & PGMV,ZRCP0(1,1,YYTRCP0%M_R),ZRCP9(1,1,YYTRCP9%M_CP), &
   & ZGWFT0,ZGWFT9,ZGWFL,ZGWFM, &
   & ZNHPRE0F,ZNHPRE9F,ZNHPRE0H,ZNHPRE9H, &
   & ZPRE0F,ZPRE9F,ZPRE0,ZPRE9, &
   & ZXYB0,ZXYB9, &
   & ZW0_PHY,ZW9_PHY,ZW0L_PHY,ZW0M_PHY,ZPRE0F_PHY,ZPRE9F_PHY,ZPRE0_PHY,ZPRE9_PHY,&
   & ZPREHYD0F_PHY,ZPREHYD9F_PHY,ZPREHYD0_PHY,ZPREHYD9_PHY, &
   & ZXYB0_PHY,ZXYB9_PHY)

  CALL MF_PHYS(YDGMV,YDSURF,&
   & IBL,KGPCOMP,IST,IEND,IGL1,IGL2,IGL3,IGL4,IOFF,KSTGLO, &
   & LDCONFX,LDRETCFOU,LDWRTCFOU0,PDTPHY, &
   & YDCSGEOM,YDGSGEOM,YDOROG,ZOROGL,ZOROGM, &
   & RCUCONVCA(IOFF:IOFF+ICEND-1),RNLCONVCA(IOFF:IOFF+ICEND-1), &
   & PGMV,PGMVS,PGFL,&
   & ZW0_PHY,ZW0L_PHY,ZW0M_PHY,ZRCP0,ZPHI0,ZPHIF0, &
   & ZPREHYD0_PHY,ZPREHYD0F_PHY,ZPRE0_PHY,ZPRE0F_PHY,ZXYB0_PHY, &
   & ZVCRS0(1,0,YYTVC0%M_VCASRSH), &
   & ZW9_PHY,ZRCP9,ZPHI9,ZPHIF9, &
   & ZPREHYD9_PHY,ZPREHYD9F_PHY,ZPRE9_PHY,ZPRE9F_PHY,ZXYB9_PHY, &
   & ZKOZO,PGPSDT2D, &
   & ZCTY0, &
   & ZSLBUF1AU,PB2,&
   & PGMVT1,PGMVT1S,PGFLT1, &
   & PSP_SB,PSP_SG,PSP_RR,&
   & PSD_VF,PSD_VP,PSD_VV,PSD_VH, &
   & PSD_VA,PSD_VC,PSD_DI,PSD_VD,PSD_SFL,PSD_SFO,&
   & PEMTD,PEMTU,PTRSW,PRMOON,ZGPAR, &
   & PGDEOSI,PGUEOSI,PGMU0,PGMU0_MIN,PGMU0_MAX, &
   & PGDEOTI,PGDEOTI2,PGUEOTI,PGUEOTI2,PGEOLT,PGEOXT, &
   & PGRPROX,PGMIXP,PGFLUXC,PGRSURF, &
   & ZDHSF,ZALB,ZCAPE,ZCLCC,ZCLCH,ZCLCL,ZCLCM,ZCLCT,ZCLPH,ZCT, &
   & ZDIFCQ,ZDIFCQN,ZDIFCQL,ZDIFCS,ZDIFTQ,ZDIFTQN,ZDIFTQL,ZDIFTS, &
   & ZFCCQL,ZFCCQN,ZFCHOZ,ZFCHSP,ZFCLL,ZFCLN,ZFCQNNG,ZFCQLNG,ZFCQNG, &
   & ZFCS,ZFCSQL,ZFCSQN,ZFEVL,ZFEVN,ZFEVV,ZFGEL,ZFGELS,ZFLWSP,ZFONTE, &
   & ZFPLCL,ZFPLCN,ZFPLCG,ZFPLCH,ZFPLSL,ZFPLSN,ZFPLSG,ZFPLSH,&
   & ZFRMH,ZFRSO,ZFRSOC,ZFRSODS,ZFRSOLU, &
   & ZFRSDNI,ZFRSOPS,ZFRSOPT,ZFRTH,ZFRTHC,ZFRTHDS,ZFTR,ZGZ0,ZGZ0H,ZNEB, &
   & ZQCLS,ZQICE,ZQLI,ZQS, &
   & ZRH,ZRHCLS,ZRUISL,ZRUISP,ZRUISS, &
   & ZSTRCU,ZSTRCV,ZSTRDU,ZSTRDV,ZSTRMU,ZSTRMV,ZSTRTU,ZSTRTV, &
   & ZDIFCQLC,ZDIFCQIC,ZFIMCC, &
   & ZFEDQLC,ZFEDQIC,ZFEDQRC,ZFEDQSC,ZFCNEGQLC,ZFCNEGQIC,ZFCNEGQRC,ZFCNEGQSC, &
   & ZUCLS,ZVCLS,ZTCLS,ZUGST,ZVGST, &
   & ZMOCON,ZFDIS, &
   & ZFHPCL,ZFHPCN,ZFHPSL,ZFHPSN,ZFHSCL,ZFHSCN,ZFHSSL,ZFHSSN, &
   & ZFEPFP, ZFCMPCQ, ZFCMPSN, ZFCMPSL,&
   & ZTENDU,ZTENDV, &
   & ZQSOL, &
   & ZFPFPSL,ZFPFPSN,ZFPFPCL,ZFPFPCN,ZFPEVPSL,ZFPEVPSN, &
   & ZFPEVPCL,ZFPEVPCN,ZDRNSHF, &
   & ZFCQRNG, ZFCQSNG, ZDIAGH,PTRAJ_PHYS)

ENDIF

!*       4.4.2   Store phy. tends.

IF ( LPC_FULL.AND.(.NOT.LPC_CHEAP).AND.LSLAG.AND.(LMPHYS.OR.LSIMPH) ) THEN

  CALL CP_PTRSLB1(ISLB1U9,ISLB1V9,ISLB1T9,ISLB1VD9,ISLB1GFL9)

  ! * currently valid only for SL2TL advection scheme.
  !   Remarks KY:
  !   - PC scheme with Eulerian scheme: physics is passed differently
  !     from predictor to corrector step, and no call of CPG_PT_ULP is done.
  !   - LPC_CHEAP: physics is passed differently from predictor to
  !     corrector step (in LAPINEB), and no call of CPG_PT_ULP is done.
  !   - pressure departure variable: its diabatic tendency is currently
  !     assumed to be zero and it is ignored.
  LLGET=(NCURRENT_ITER > 0)
  CALL CPG_PT_ULP(YDGMV,IST,IEND,LLGET,NFLSA,NFLEN, &
   & PTENDU=ZSLBUF1AU(1,ISLB1U9), &
   & PTENDV=ZSLBUF1AU(1,ISLB1V9), &
   & PTENDT=ZSLBUF1AU(1,ISLB1T9), &
   & PTENDVD=ZSLBUF1AU(1,ISLB1VD9), &
   & PTENDGFL=ZSLBUF1AU(1,ISLB1GFL9), &
   & PTENDSP=ZSLBUF1AU(1,MSLB1SP9), &
   & PGFLPT=PGFLPT,&
   & PGFLT1=PGFLT1,PGFL=PGFL,&
   & PGMV=PGMV,PGMVS=PGMVS)

ENDIF

!     ------------------------------------------------------------------

!*       4.5    DIAGNOSTICS.
!*              - for dynamics, uses outputs of CPG_GP (MF and ECMWF).
!*              - for physics, uses outputs of MF_PHYS (MF only).

IF (NCURRENT_ITER == 0 .AND. NPHYINT == 0) THEN
  CALL CPG_DIA(YDGMV,YDSURF,IST,IEND,ISTC,IENDC,KSTGLO,IDDHI, &
   & LDCONFX,LDDIAB,LDFSTEP,LDRESET,NMEANSTEPS,NXGSTTS,&
   & YDGSGEOM,YDCSGEOM,ZOROGL,ZOROGM, &
   & PGMV,PGFL, &
   & ZPRE0,ZPRE0F,ZXYB0, &
   & ZPHI0,ZPHIF0,ZPHI0FL,ZPHI0FM,ZRCP0, &
   & ZCTY0,PB2(1,MSLB2VVEL),ZKENE0, &
   & ZRT0L,ZRT0M,ZPRE0L,ZPRE0M, &
   & ZNHPRE0F,ZNHPRE0H,ZQCHA0L,ZQCHA0M, &
   & ZVCRS0,ZVCW0F,ZRDLR0, &
   & PSD_VF,PSP_SG,PSP_SB,PSP_RR,&
   & ZDHSF, &
   & ZALB,ZCAPE,ZCLCC,ZCLCH,ZCLCL,ZCLCM,ZCLCT,ZCLPH,ZCT, &
   & ZDIFCQ,ZDIFCQN,ZDIFCQL,ZDIFCS,ZDIFTQ,ZDIFTQN,ZDIFTQL,ZDIFTS, &
   & ZFCCQL,ZFCCQN,ZFCHSP,ZFCLL,ZFCLN,ZFCQNNG,ZFCQLNG,ZFCQNG,ZFCS, &
   & ZFCSQL,ZFCSQN,ZFEVL,ZFEVN,ZFEVV,ZFGEL,ZFGELS,ZFLWSP,ZFONTE, &
   & ZFPLCL,ZFPLCN,ZFPLCG,ZFPLCH,ZFPLSL,ZFPLSN,ZFPLSG,ZFPLSH,&
   & ZFRMH,ZFRSO,ZFRSOC,ZFRSODS,ZFRSOLU, &
   & ZFRSDNI,ZFRSOPS,ZFRSOPT,ZFRTH,ZFRTHC,ZFRTHDS,ZFTR,ZGZ0,ZGZ0H,ZNEB, &
   & ZQICE,ZQLI,ZQRAIN,ZQSNOW,ZQS,PSD_XA, &
   & ZRH,ZRHCLS,ZRUISL,ZRUISP,ZRUISS, &
   & ZSTRCU,ZSTRCV,ZSTRDU,ZSTRDV,ZSTRTU,ZSTRTV, &
   & ZUCLS,ZVCLS,ZTCLS,ZQCLS,ZUGST,ZVGST, &
   & ZMOCON,ZFDIS, &
   & ZFHPCL,ZFHPCN,ZFHPSL,ZFHPSN,ZFHSCL,ZFHSCN,ZFHSSL,ZFHSSN, &
   & ZFEPFP,ZFCMPCQ,ZFCMPSN,ZFCMPSL, &
   & ZFPFPSL,ZFPFPSN,ZFPFPCL,ZFPFPCN,ZFPEVPSL,ZFPEVPSN, &
   & ZFPEVPCL,ZFPEVPCN,ZGPAR, &
   & ZFCQRNG,ZFCQSNG,ZDIAGH,PSD_PF, &
   & PGMVTNDSI_DDH,PGMVTNDHD_DDH,PGFLTNDHD_DDH,ZATND,&
   & ZDHCV,ZDRNSHF)
ENDIF

IF (LSLDIA .AND. (NCURRENT_ITER == NSITER) .AND. NPHYINT == 0 ) THEN
  ! * Calculate and print SL dynamics diagnostics.
  CALL CPDYSLDIA(NPROMA,LDFSTEP,IST,IEND,NFLEVG, &
   & YDGSGEOM,YDCSGEOM, &
   & PGMVS(1,YT0%MSP),ZXYB0(1,1,YYTXYB0%M_DELP),ZPRE0F, &
   & PGMV(1,1,YT0%MT),PGFL,PEXTRA)
ENDIF

!     ------------------------------------------------------------------

!*       5.    DYNAMICS.
!              ---------

!*       5.1   Call dynamics.

IF (YSD_VF%YLSM%LSET) THEN
  ZLSM(IST:IEND)=PSD_VF(IST:IEND,YSD_VF%YLSM%MP)
ELSE
  ZLSM(IST:IEND)=0.0_JPRB
ENDIF
IF (YSP_RR%YT%LSET) THEN
  ZTSOL(IST:IEND)=PSP_RR(IST:IEND,YSP_RR%YT%MP0)
ELSE
  ZTSOL(IST:IEND)=PGMV(IST:IEND,NFLEVG,YT0%MT)
ENDIF

CALL CPG_DYN(YDGMV, &
 !---------------------------------------------------------------------
 ! - INPUT .
 & IST,IEND,PBETADT,PDT, &
 & SLHDA(IOFF),SLHDD0(IOFF), &
 & YDCSGEOM,YDGSGEOM,YDOROG,ZOROGL,ZOROGM, &
 & ZPRE0,ZXYB0(1,1,YYTXYB0%M_RDELP),ZUVH0, &
 & ZPHI0,ZPHIF0,ZRCP0, &
 & ZCTY0,ZKENE0, &
 & ZVCRS0,ZVCW0F,ZWDLW0F, &
 & ZVCRSSA9F,ZRDLR0,ZRDLR9, &
 & ZLSM,ZTSOL,ZQSOL, &
 & ZATND,ZDBBC,ZRDPHI,ZGWT0,ZGWT9,&
 & ZNHX0,ZNHX9,&
 & PGFL, &
 !---------------------------------------------------------------------
 ! - INPUT/OUTPUT .
 & KSETTLOFF,PGFLPC,ZGWS,PGMV,PGMVS, &
 & ZSLBUF1AU,PB2,PGMVT1,PGMVT1S,PGFLT1,PGMVTNDSI_DDH,PTRAJ_SLAG)

!*       5.2   Update PB1.

IF (LDUSEPB1) THEN
  DO JFLD=1,NFLDSLB1
!DIR$ PREFERVECTOR
!DIR$ IVDEP
!DIR$ NOINTERCHANGE
    DO JROF=KSTGLO,MIN(KSTGLO-1+NPROMA,KGPCOMP)
      PB1(YDSL%NSLCORE(JROF),JFLD)=ZSLBUF1AU(JROF-KSTGLO+1,JFLD)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!*       6.    FINAL PART OF NON-LAGGED GRID-POINT COMPUTATIONS.
!              -------------------------------------------------

CALL CPG_END(YDGMV,YDSURF, &
 !---------------------------------------------------------------------
 ! - INPUT .
 & IST,IEND,ISTC,IENDC,IBL,KSTGLO,LDCONFX,LDDIAB, &
 & YDGSGEOM%GM,ZQS,PSP_RR,PSP_SG, &
 !---------------------------------------------------------------------
 ! - INPUT/OUTPUT .
 & PGFL,ZGPAR,PGMV,PGMVS,PTRAJ_PHYS)

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CPG',1,ZHOOK_HANDLE)
END SUBROUTINE CPG
