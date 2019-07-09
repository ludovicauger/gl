#ifdef RS6K
@PROCESS NOCHECK
#endif
SUBROUTINE CPG(&
 !---------------------------------------------------------------------
 ! - INPUT .
 & LDCONFX,LD_DFISTEP,LDRETCFOU,LDWRTCFOU0,LDFSTEP,LDRESET,LDDIAB,LDSLPHY,LDUSEPB1,&
 & KGPCOMP,KSTGLO,YDGSGEOM,YDCSGEOM,YDOROG, &
 & PDT,PDTPHY,PTE,PBETADT,YDSL,PGFLSLP,PSAVTEND,PGMVTNDHD_DDH,PGFLTNDHD_DDH,PGPSDT2D, &
 & PFORCEU,PFORCEV,PFORCET,PFORCEQ, &
 & PGP2DSPP, &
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
 & PGMVTNDSL_DDH,PGFLTNDSL_DDH)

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
!   2013-11, J. Masek: Passing intermittency arrays for ACRANEB2.
!   M.Derkova 13-04-16: bugfix for SPPT after Ch.Wittmann
! End Modifications
!-------------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : NDGENL, NPROMDLW, NPROMDLR, &
 & NPROMVC,  NPROMA,  NPROMM,  NPROMNH, &
 & NPROMVC9, NPROMA9, NPROMM9, NPROMNH9
USE YOMDIMV  , ONLY : NFLEVG, NFLSA, NFLEN
USE YOMDIMF  , ONLY : NFTHER
USE YOMSLPHY , ONLY : NVTEND
USE YOMCT0   , ONLY : LSLAG    ,LPC_FULL ,LPC_CHEAP
USE YOMDYN   , ONLY : NCURRENT_ITER, NSITER, SLHDA, SLHDD0
USE YOMDYNA  , ONLY : LSLDIA
USE YOMGC    , ONLY : TGSGEOM ,TOROG
USE YOMGEM   , ONLY : TCSGEOM ,NGPTOT
USE YOMMP    , ONLY : NFRSTLOFF
USE YOMSC2   , ONLY : NFLDSLB1 ,NFLDSLB2
USE YOM_YGFL , ONLY : YGFL
USE YOMPHY   , ONLY : LMPHYS,NSORAYFR
USE YOMSIMPHL, ONLY : LSIMPH
USE YOMDPHY  , ONLY : NVEXTRDYN,NVCLIS   ,NTSSG
USE YOMLDDH  , ONLY : LSDDH
USE YOMMDDH  , ONLY : NDHCVSUN, NDIMSIGMV
USE YOMXFU   , ONLY : NMEANSTEPS, NXGSTTS
USE SURFACE_FIELDS_MIX  , ONLY :  YSP_RR, YSD_VF, &
 & YSP_SBD, YSP_SGD, YSP_RRD, YSD_VFD, YSD_VPD, YSD_VVD, YSD_VHD, YSD_VAD, &
 & YSD_VCD, YSD_VDD, YSD_SFLD, YSD_SFOD, YSD_XAD
USE PTRSLB1  , ONLY : MSLB1UP9 ,MSLB1VP9 ,MSLB1TP9 ,MSLB1GFLP9,MSLB1SP9
USE PTRSLB2  , ONLY : MSLB2VVEL
USE YOMGMV   , ONLY : YT0      ,YT1      ,NDIMGMV  ,NDIMGMVS
USE YOMPARAR , ONLY : NGPAR
USE YOMCOAPHY, ONLY : NPHYINT
USE PAR_RDLR , ONLY : JP_DIMR9 ,JP_DIMR0
USE YOE_CUCONVCA, ONLY : RCUCONVCA, RNLCONVCA
USE INTDYN_MOD,ONLY : YYTVC0   ,YYTTND   ,YYTHW0   ,YYTCTY0  , &
 & YYTRCP0  ,YYTRCP9  ,YYTXYB0_PHY,YYTXYB9_PHY,YYTXYB0  ,YYTXYB9
USE EINT_MOD , ONLY : SL_STRUCT
USE YOMSPSDT , ONLY : YGPSDT
USE SPP_MOD  , ONLY : YSPP

!     ------------------------------------------------------------------

IMPLICIT NONE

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
TYPE(TGSGEOM)     ,INTENT(IN)    :: YDGSGEOM
TYPE(TCSGEOM)     ,INTENT(IN)    :: YDCSGEOM
TYPE(TOROG)       ,INTENT(IN)    :: YDOROG
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDT
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDTPHY
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTE
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBETADT
TYPE(SL_STRUCT),   INTENT(IN)    :: YDSL
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLSLP(NPROMA,NFLEVG,YGFL%NDIMSLP)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSAVTEND(NPROMA,NFLEVG,NVTEND)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGMVTNDHD_DDH(NPROMA,NFLEVG,2+NFTHER)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLTNDHD_DDH(NPROMA,NFLEVG,1)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGPSDT2D(NPROMA,YGPSDT%NG2D)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGP2DSPP(NPROMA,YSPP%N2D)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFORCEU(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFORCEV(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFORCET(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFORCEQ(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV(NPROMA,NFLEVG,NDIMGMV)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVS(NPROMA,NDIMGMVS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFL(NPROMA,NFLEVG,YGFL%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLPC(NPROMA,NFLEVG,YGFL%NDIMPC)
REAL(KIND=JPRB),   INTENT(INOUT) :: PGFLPT(NPROMA,NFLEVG,YGFL%NDIMPT)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSP_SB(NPROMA,YSP_SBD%NLEVS,YSP_SBD%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSP_SG(NPROMA,YSP_SGD%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSP_RR(NPROMA,YSP_RRD%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_VF(NPROMA,YSD_VFD%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_VP(NPROMA,YSD_VPD%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_VV(NPROMA,YSD_VVD%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_VH(NPROMA,YSD_VHD%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_VA(NPROMA,YSD_VAD%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_VC(NPROMA,YSD_VCD%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_VD(NPROMA,YSD_VDD%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_SFL(NPROMA,YSD_SFLD%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_SFO(NPROMA,YSD_SFOD%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_XA(NPROMA,YSD_XAD%NLEVS,YSD_XAD%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PEMTD(NPROMA,1:NFLEVG+1)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PEMTU(NPROMA,1:NFLEVG+1)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTRSW(NPROMA,1:NFLEVG+1)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRMOON(NPROMA)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVTNDSI_DDH(NPROMA,NFLEVG,NDIMSIGMV)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGDEOSI(NPROMM,0:NFLEVG,2)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGUEOSI(NPROMM,0:NFLEVG,2)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMU0(NPROMM,NSORAYFR)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMU0_MIN(NPROMM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMU0_MAX(NPROMM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGDEOTI(NPROMM,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGDEOTI2(NPROMM,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGUEOTI(NPROMM,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGUEOTI2(NPROMM,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGEOLT(NPROMM,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGEOXT(NPROMM,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGRPROX(NPROMM,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMIXP(NPROMM,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLUXC(NPROMM,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGRSURF(NPROMM)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PB1(YDSL%NASLB1,NFLDSLB1)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PB2(NPROMA,NFLDSLB2)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGMVT1(NPROMA,NFLEVG,YT1%NDIM)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGMVT1S(NPROMA,YT1%NDIMS)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGFLT1(NPROMA,NFLEVG,YGFL%NDIM1)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PEXTRA(NPROMA,NFLEVG,NVEXTRDYN)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGMVTNDSL_DDH(NPROMA,NFLEVG,2+NFTHER)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGFLTNDSL_DDH(NPROMA,NFLEVG,YGFL%NUMFLDS)

!     ------------------------------------------------------------------

! - semi-reduced derivatives of orography.
REAL(KIND=JPRB) :: ZOROGL(NPROMA)                    ! cf. POROGL in CPG_GP
REAL(KIND=JPRB) :: ZOROGM(NPROMA)                    ! cf. POROGM in CPG_GP
! - other auxiliary quantities at time 0.
REAL(KIND=JPRB) :: ZPRE0(NPROMA,0:NFLEVG)            ! cf. PRE0 in CPG_GP
REAL(KIND=JPRB) :: ZPRE0F(NPROMA,NFLEVG)             ! cf. PRE0F in CPG_GP
REAL(KIND=JPRB) :: ZPRE0L(NPROMA)                    ! cf. PRE0L in CPG_GP
REAL(KIND=JPRB) :: ZPRE0M(NPROMA)                    ! cf. PRE0M in CPG_GP
REAL(KIND=JPRB) :: ZNHPRE0F(NPROMNH,NFLEVG)          ! cf. PNHPRE0F in CPG_GP
REAL(KIND=JPRB) :: ZNHPRE0H(NPROMNH,0:NFLEVG)        ! cf. PNHPRE0H in CPG_GP
REAL(KIND=JPRB) :: ZPRE0_PHY(NPROMA,0:NFLEVG)        ! true pressure for physics (/= ZPRE0 in NH, = in H)
REAL(KIND=JPRB) :: ZPRE0F_PHY(NPROMA,NFLEVG)         ! true pressure for physics (/= ZPRE0F in NH, = in H)
REAL(KIND=JPRB) :: ZRT0L(NPROMA,NFLEVG)              ! cf. PRT0L in CPG_GP
REAL(KIND=JPRB) :: ZRT0M(NPROMA,NFLEVG)              ! cf. PRT0M in CPG_GP
REAL(KIND=JPRB) :: ZXYB0(NPROMA,NFLEVG,YYTXYB0%NDIM) ! cf. PXYB0 in CPG_GP
REAL(KIND=JPRB) :: ZUVH0(NPROMA,0:NFLEVG,YYTHW0%NDIM)! cf. PUVH0 in CPG_GP
REAL(KIND=JPRB) :: ZRCP0(NPROMA,NFLEVG,YYTRCP0%NDIM) ! cf. PRCP0 in CPG_GP
REAL(KIND=JPRB) :: ZPHI0(NPROMA,0:NFLEVG)            ! cf. PHI0 in CPG_GP
REAL(KIND=JPRB) :: ZPHIF0(NPROMA,NFLEVG)             ! cf. PHIF0 in CPG_GP
REAL(KIND=JPRB) :: ZPHI0FL(NPROMA,NFLEVG)            ! cf. PHI0FL in CPG_GP
REAL(KIND=JPRB) :: ZPHI0FM(NPROMA,NFLEVG)            ! cf. PHI0FM in CPG_GP
REAL(KIND=JPRB) :: ZCTY0(NPROMA,0:NFLEVG,YYTCTY0%NDIM) ! cf. PCTY0 in CPG_GP
REAL(KIND=JPRB) :: ZGWFT0(NPROMA,NFLEVG)             ! cf. PGWFT0 in CPG_GP
REAL(KIND=JPRB) :: ZKENE0(NPROMA,NFLEVG)             ! cf. PKENE0 in CPG_GP
REAL(KIND=JPRB) :: ZVCRS0(NPROMVC,0:NFLEVG,YYTVC0%NDIM) ! arrays for LVERCOR=T at time t
REAL(KIND=JPRB) :: ZVCW0F(NPROMVC,NFLEVG)            ! cf. PVCW0F in CPG_GP
REAL(KIND=JPRB) :: ZWDLW0F(NPROMDLW,NFLEVG)          ! cf. PWDLW0F in CPG_GP
REAL(KIND=JPRB) :: ZRDLR0(NPROMDLR,0:NFLEVG,JP_DIMR0)
REAL(KIND=JPRB) :: ZRDLR9(NPROMDLR,0:NFLEVG,JP_DIMR9)
REAL(KIND=JPRB) :: ZW0_PHY(NPROMM,NFLEVG)            ! for 3Dturb or AROME
REAL(KIND=JPRB) :: ZW0L_PHY(NPROMM,NFLEVG)           ! for 3Dturb
REAL(KIND=JPRB) :: ZW0M_PHY(NPROMM,NFLEVG)           ! for 3Dturb
REAL(KIND=JPRB) :: ZNHX0(NPROMA,NFLEVG)              ! cf. PNHXT0 in CPG_GP
REAL(KIND=JPRB) :: ZQCHA0L(NPROMNH,NFLEVG)           ! cf. PQCHA0L in CPG_GP
REAL(KIND=JPRB) :: ZQCHA0M(NPROMNH,NFLEVG)           ! cf. PQCHA0M in CPG_GP
REAL(KIND=JPRB) :: ZDBBC(NPROMNH)                    ! cf. PDBBC in CPG_GP
REAL(KIND=JPRB) :: ZRDPHI(NPROMNH,NFLEVG)            ! cf. PRDPHI in CPG_GP
REAL(KIND=JPRB) :: ZGWT0(NPROMNH,NFLEVG)             ! cf. PGWT0 in CPG_GP
REAL(KIND=JPRB) :: ZGWS(NPROMNH)                     ! cf. PGWS in CPG_GP
REAL(KIND=JPRB) :: ZGWFL(NPROMNH,NFLEVG)             ! cf. PGWFL in CPG_GP
REAL(KIND=JPRB) :: ZGWFM(NPROMNH,NFLEVG)             ! cf. PGWFM in CPG_GP
REAL(KIND=JPRB) :: ZPREHYD0F_PHY(NPROMM,NFLEVG)
REAL(KIND=JPRB) :: ZPREHYD0_PHY(NPROMM,0:NFLEVG)
REAL(KIND=JPRB) :: ZXYB0_PHY(NPROMM,NFLEVG,YYTXYB0_PHY%NDIM)
! - adiabatic Lagrangian tendencies
REAL(KIND=JPRB) :: ZATND(NPROMA,NFLEVG,YYTTND%NDIM)
! - miscellaneous NPROMA-dimensioned arrays.
REAL(KIND=JPRB) :: ZKOZO(NPROMA,NFLEVG*NVCLIS+1)     ! cf. PKOZO in CPG_GP
REAL(KIND=JPRB) :: ZNEB(NPROMA,NFLEVG)               ! cf. PNEB in MF_PHYS
REAL(KIND=JPRB) :: ZQLI(NPROMA,NFLEVG)               ! cf. PQLI in CPG_GP
REAL(KIND=JPRB) :: ZQICE(NPROMA,NFLEVG)              ! cf. PQICE in CPG_GP
REAL(KIND=JPRB) :: ZQRAIN(NPROMA,NFLEVG)             ! cf. PQRAIN in CPG_GP
REAL(KIND=JPRB) :: ZQSNOW(NPROMA,NFLEVG)             ! cf. PQSNOW in CPG_GP
REAL(KIND=JPRB) :: ZRH(NPROMA,NFLEVG)                ! cf. PRH in MF_PHYS
REAL(KIND=JPRB) :: ZQS(NPROMA)                       ! cf. PQS in MF_PHYS
REAL(KIND=JPRB) :: ZQSOL(NPROMA)                     ! cf. PQSOL in MF_PHYS
REAL(KIND=JPRB) :: ZDHSF(NPROMA)                     ! cf. PDHSF in CPG_DIA
REAL(KIND=JPRB) :: ZDHCV(NPROMA,0:NFLEVG,NDHCVSUN)   ! cf. PDHCV in CPG_DIA
REAL(KIND=JPRB) :: ZCLCT(NPROMA)                     ! cf. PCLCT in MF_PHYS

! - quantities for physics (with dimension NPROMM, to be gathered in bigger structures later).
REAL(KIND=JPRB) :: ZDIFCQ(NPROMM,0:NFLEVG)           ! cf. PDIFCQ in MF_PHYS
REAL(KIND=JPRB) :: ZDIFCQL(NPROMM,0:NFLEVG)          ! cf. PDIFCQL in MF_PHYS
REAL(KIND=JPRB) :: ZDIFCQN(NPROMM,0:NFLEVG)          ! cf. PDIFCQN in MF_PHYS
REAL(KIND=JPRB) :: ZDIFCS(NPROMM,0:NFLEVG)           ! cf. PDIFCS in MF_PHYS
REAL(KIND=JPRB) :: ZDIFTQ(NPROMM,0:NFLEVG)           ! cf. PDIFTQ in MF_PHYS
REAL(KIND=JPRB) :: ZDIFTQL(NPROMM,0:NFLEVG)          ! cf. PDIFTQL in MF_PHYS
REAL(KIND=JPRB) :: ZDIFTQN(NPROMM,0:NFLEVG)          ! cf. PDIFTQN in MF_PHYS
REAL(KIND=JPRB) :: ZDIFTS(NPROMM,0:NFLEVG)           ! cf. PDIFTS in MF_PHYS
REAL(KIND=JPRB) :: ZFCCQL(NPROMM,0:NFLEVG)           ! cf. PFCCQL in MF_PHYS
REAL(KIND=JPRB) :: ZFCCQN(NPROMM,0:NFLEVG)           ! cf. PFCCQN in MF_PHYS
REAL(KIND=JPRB) :: ZFCSQL(NPROMM,0:NFLEVG)           ! cf. PFCSQL in MF_PHYS
REAL(KIND=JPRB) :: ZFCSQN(NPROMM,0:NFLEVG)           ! cf. PFCSQN in MF_PHYS
REAL(KIND=JPRB) :: ZFCQLNG(NPROMM,0:NFLEVG)          ! cf. PFCQLNG in MF_PHYS
REAL(KIND=JPRB) :: ZFCQNNG(NPROMM,0:NFLEVG)          ! cf. PFCQNNG in MF_PHYS
REAL(KIND=JPRB) :: ZFCQNG(NPROMM,0:NFLEVG)           ! cf. PFCQNG in MF_PHYS
REAL(KIND=JPRB) :: ZFPLCL(NPROMM,0:NFLEVG)           ! cf. PFPLCL in MF_PHYS
REAL(KIND=JPRB) :: ZFPLCN(NPROMM,0:NFLEVG)           ! cf. PFPLCN in MF_PHYS
REAL(KIND=JPRB) :: ZFPLCG(NPROMM,0:NFLEVG)           ! cf. PFPLCG in MF_PHYS
REAL(KIND=JPRB) :: ZFPLCH(NPROMM,0:NFLEVG)           ! cf. PFPLCH in MF_PHYS
REAL(KIND=JPRB) :: ZFPLSL(NPROMM,0:NFLEVG)           ! cf. PFPLSL in MF_PHYS
REAL(KIND=JPRB) :: ZFPLSN(NPROMM,0:NFLEVG)           ! cf. PFPLSN in MF_PHYS
REAL(KIND=JPRB) :: ZFPLSG(NPROMM,0:NFLEVG)           ! cf. PFPLSG in MF_PHYS
REAL(KIND=JPRB) :: ZFPLSH(NPROMM,0:NFLEVG)           ! cf. PFPLSH in MF_PHYS
REAL(KIND=JPRB) :: ZFPFPSL(NPROMM,0:NFLEVG)          ! cf. PFPFPSL in MF_PHYS.
REAL(KIND=JPRB) :: ZFPFPSN(NPROMM,0:NFLEVG)          ! cf. PFPFPSN in MF_PHYS.
REAL(KIND=JPRB) :: ZFPFPCL(NPROMM,0:NFLEVG)          ! cf. PFPFPCL in MF_PHYS.
REAL(KIND=JPRB) :: ZFPFPCN(NPROMM,0:NFLEVG)          ! cf. PFPFPCN in MF_PHYS.
REAL(KIND=JPRB) :: ZFPEVPSL(NPROMM,0:NFLEVG)         ! cf. PFPEVPSL in MF_PHYS.
REAL(KIND=JPRB) :: ZFPEVPSN(NPROMM,0:NFLEVG)         ! cf. PFPEVPSN in MF_PHYS.
REAL(KIND=JPRB) :: ZFPEVPCL(NPROMM,0:NFLEVG)         ! cf. PFPEVPCL in MF_PHYS.
REAL(KIND=JPRB) :: ZFPEVPCN(NPROMM,0:NFLEVG)         ! cf. PFPEVPCN in MF_PHYS.
REAL(KIND=JPRB) :: ZFRSO(NPROMM,0:NFLEVG,NTSSG+1)    ! cf. PFRSO in MF_PHYS
REAL(KIND=JPRB) :: ZFRTH(NPROMM,0:NFLEVG,NTSSG+1)    ! cf. PFRTH in MF_PHYS
REAL(KIND=JPRB) :: ZSTRCU(NPROMM,0:NFLEVG)           ! cf. PSTRCU in MF_PHYS
REAL(KIND=JPRB) :: ZSTRCV(NPROMM,0:NFLEVG)           ! cf. PSTRCV in MF_PHYS
REAL(KIND=JPRB) :: ZSTRDU(NPROMM,0:NFLEVG)           ! cf. PSTRDU in MF_PHYS
REAL(KIND=JPRB) :: ZSTRDV(NPROMM,0:NFLEVG)           ! cf. PSTRDV in MF_PHYS
REAL(KIND=JPRB) :: ZSTRTU(NPROMM,0:NFLEVG)           ! cf. PSTRTU in MF_PHYS
REAL(KIND=JPRB) :: ZSTRTV(NPROMM,0:NFLEVG)           ! cf. PSTRTV in MF_PHYS
REAL(KIND=JPRB) :: ZSTRMU(NPROMM,0:NFLEVG)           ! cf. PSTRMU in MF_PHYS
REAL(KIND=JPRB) :: ZSTRMV(NPROMM,0:NFLEVG)           ! cf. PSTRMV in MF_PHYS
REAL(KIND=JPRB) :: ZDIFCQLC(NPROMM,0:NFLEVG)         ! cf. PDIFCQLC in MF_PHYS
REAL(KIND=JPRB) :: ZDIFCQIC(NPROMM,0:NFLEVG)         ! cf. PDIFCQIC in MF_PHYS
REAL(KIND=JPRB) :: ZFIMCC (NPROMM,0:NFLEVG)          ! cf. PFIMCC in MF_PHYS
REAL(KIND=JPRB) :: ZFEDQLC(NPROMM,0:NFLEVG)          ! cf. PFEDQLC in MF_PHYS
REAL(KIND=JPRB) :: ZFEDQIC(NPROMM,0:NFLEVG)          ! cf. PFEDQIC in MF_PHYS
REAL(KIND=JPRB) :: ZFEDQRC(NPROMM,0:NFLEVG)          ! cf. PFEDQRC in MF_PHYS
REAL(KIND=JPRB) :: ZFEDQSC(NPROMM,0:NFLEVG)          ! cf. PFEDQSC in MF_PHYS
REAL(KIND=JPRB) :: ZFCNEGQLC(NPROMM,0:NFLEVG)        ! cf. PFCNEGQLC in MF_PHYS
REAL(KIND=JPRB) :: ZFCNEGQIC(NPROMM,0:NFLEVG)        ! cf. PFCNEGQIC in MF_PHYS
REAL(KIND=JPRB) :: ZFCNEGQRC(NPROMM,0:NFLEVG)        ! cf. PFCNEGQRC in MF_PHYS
REAL(KIND=JPRB) :: ZFCNEGQSC(NPROMM,0:NFLEVG)        ! cf. PFCNEGQSC in MF_PHYS
REAL(KIND=JPRB) :: ZFRMH(NPROMM,0:NFLEVG)            ! cf. PFRMH in MF_PHYS
REAL(KIND=JPRB) :: ZFCHOZ(NPROMM,0:NFLEVG)           ! cf. PFCHOZ in MF_PHYS
REAL(KIND=JPRB) :: ZFDIS (NPROMM,0:NFLEVG)           ! cf. PFDIS in MF_PHYS
REAL(KIND=JPRB) :: ZFHPSL(NPROMM,0:NFLEVG)           ! cf. PFHPSL in MF_PHYS
REAL(KIND=JPRB) :: ZFHPSN(NPROMM,0:NFLEVG)           ! cf. PFHPSN in MF_PHYS
REAL(KIND=JPRB) :: ZFHPCL(NPROMM,0:NFLEVG)           ! cf. PFHPCL in MF_PHYS
REAL(KIND=JPRB) :: ZFHPCN(NPROMM,0:NFLEVG)           ! cf. PFHPCN in MF_PHYS
REAL(KIND=JPRB) :: ZFHSCL(NPROMM,0:NFLEVG)           ! cf. PFHSCL in MF_PHYS
REAL(KIND=JPRB) :: ZFHSCN(NPROMM,0:NFLEVG)           ! cf. PFHSCN in MF_PHYS
REAL(KIND=JPRB) :: ZFHSSL(NPROMM,0:NFLEVG)           ! cf. PFHSSL in MF_PHYS
REAL(KIND=JPRB) :: ZFHSSN(NPROMM,0:NFLEVG)           ! cf. PFHSSN in MF_PHYS
REAL(KIND=JPRB) :: ZFEPFP(NPROMM,0:NFLEVG)           ! cf. PFEPFP  in MF_PHYS
REAL(KIND=JPRB) :: ZFCMPCQ(NPROMM,0:NFLEVG)          ! cf. PFCMPCQ in MF_PHYS
REAL(KIND=JPRB) :: ZFCMPSN(NPROMM,0:NFLEVG)          ! cf. PFCMPSN in MF_PHYS
REAL(KIND=JPRB) :: ZFCMPSL(NPROMM,0:NFLEVG)          ! cf. PFCMPSL in MF_PHYS
REAL(KIND=JPRB) :: ZFRSOC(NPROMM,0:1)                ! cf. PFRSOC in MF_PHYS
REAL(KIND=JPRB) :: ZFRTHC(NPROMM,0:1)                ! cf. PFRTHC in MF_PHYS
REAL(KIND=JPRB) :: ZFCHSP(NPROMM,YSP_SBD%NLEVS)      ! cf. PFCHSP in MF_PHYS
REAL(KIND=JPRB) :: ZFCLL(NPROMM,NTSSG+1)             ! cf. PFCLL in MF_PHYS
REAL(KIND=JPRB) :: ZFCLN(NPROMM,NTSSG+1)             ! cf. PFCLN in MF_PHYS
REAL(KIND=JPRB) :: ZFCS(NPROMM,NTSSG+1)              ! cf. PFCS in MF_PHYS
REAL(KIND=JPRB) :: ZFEVL(NPROMM,NTSSG+1)             ! cf. PFEVL in MF_PHYS
REAL(KIND=JPRB) :: ZFEVN(NPROMM,NTSSG+1)             ! cf. PFEVN in MF_PHYS
REAL(KIND=JPRB) :: ZFEVV(NPROMM)                     ! cf. PFEVV in MF_PHYS
REAL(KIND=JPRB) :: ZFLWSP(NPROMM)                    ! cf. PFLWSP in MF_PHYS
REAL(KIND=JPRB) :: ZFTR(NPROMM)                      ! cf. PFTR in MF_PHYS
REAL(KIND=JPRB) :: ZFRSODS(NPROMM)                   ! cf. PFRSODS in MF_PHYS
REAL(KIND=JPRB) :: ZFRSOPS(NPROMM)                   ! cf. PFRSOPS in MF_PHYS
REAL(KIND=JPRB) :: ZFRSDNI(NPROMM)                   ! cf. PFRSDNI in MF_PHYS
REAL(KIND=JPRB) :: ZFRTHDS(NPROMM)                   ! cf. PFRTHDS in MF_PHYS
REAL(KIND=JPRB) :: ZFONTE(NPROMM)                    ! cf. PFONTE in MF_PHYS
REAL(KIND=JPRB) :: ZFGEL(NPROMM)                     ! cf. PFGEL in MF_PHYS
REAL(KIND=JPRB) :: ZFGELS(NPROMM)                    ! cf. PFGELS in MF_PHYS
REAL(KIND=JPRB) :: ZALB(NPROMM)                      ! cf. PALB in MF_PHYS
REAL(KIND=JPRB) :: ZGZ0(NPROMM)                      ! cf. PGZ0 in MF_PHYS
REAL(KIND=JPRB) :: ZGZ0H(NPROMM)                     ! cf. PGZ0H in MF_PHYS
REAL(KIND=JPRB) :: ZRUISL(NPROMM)                    ! cf. PRUISL in MF_PHYS
REAL(KIND=JPRB) :: ZRUISP(NPROMM)                    ! cf. PRUISP in MF_PHYS
REAL(KIND=JPRB) :: ZRUISS(NPROMM)                    ! cf. PRUISS in MF_PHYS
REAL(KIND=JPRB) :: ZFRSOPT(NPROMM)                   ! cf. PFRSOPT in MF_PHYS
REAL(KIND=JPRB) :: ZFRSOLU(NPROMM)                   ! cf. PFRSOLU in MF_PHYS
REAL(KIND=JPRB) :: ZQCLS(NPROMM)                     ! cf. PQCLS in MF_PHYS
REAL(KIND=JPRB) :: ZTCLS(NPROMM)                     ! cf. PTCLS in MF_PHYS
REAL(KIND=JPRB) :: ZUCLS(NPROMM)                     ! cf. PUCLS in MF_PHYS
REAL(KIND=JPRB) :: ZVCLS(NPROMM)                     ! cf. PVCLS in MF_PHYS
REAL(KIND=JPRB) :: ZRHCLS(NPROMM)                    ! cf. PRHCLS in MF_PHYS
REAL(KIND=JPRB) :: ZCLCH(NPROMM)                     ! cf. PCLCH in MF_PHYS
REAL(KIND=JPRB) :: ZCLCM(NPROMM)                     ! cf. PCLCM in MF_PHYS
REAL(KIND=JPRB) :: ZCLCL(NPROMM)                     ! cf. PCLCL in MF_PHYS
REAL(KIND=JPRB) :: ZCLCC(NPROMM)                     ! cf. PCLCC in MF_PHYS
REAL(KIND=JPRB) :: ZCLPH(NPROMM)                     ! cf. PCLPH in MF_PHYS
REAL(KIND=JPRB) :: ZDRNSHF(NPROMM)                   ! cf. PDERNSHF in MF_PHYS
REAL(KIND=JPRB) :: ZCAPE(NPROMM)                     ! cf. PCAPE in MF_PHYS
REAL(KIND=JPRB) :: ZMOCON(NPROMM)                    ! cf. PMOCON in MF_PHYS
REAL(KIND=JPRB) :: ZUGST(NPROMM)                     ! cf. PUGST in MF_PHYS
REAL(KIND=JPRB) :: ZVGST(NPROMM)                     ! cf. PVGST in MF_PHYS
REAL(KIND=JPRB) :: ZCT(NPROMA)                       ! cf. PCT in MF_PHYS
REAL(KIND=JPRB) :: ZTENDU(NPROMM,NFLEVG)             ! cf. PTENDU in MF_PHYS
REAL(KIND=JPRB) :: ZTENDV(NPROMM,NFLEVG)             ! cf. PTENDV in MF_PHYS
REAL(KIND=JPRB) :: ZFCQRNG(NPROMM,0:NFLEVG)          ! cf. PFCQRNG in MF_PHYS
REAL(KIND=JPRB) :: ZFCQSNG(NPROMM,0:NFLEVG)          ! cf. PFCQSNG in MF_PHYS
REAL(KIND=JPRB) :: ZDIAGH(NPROMM)                    ! cf. PDIAGH in MF_Phys
! - quantities at time 9
REAL(KIND=JPRB) :: ZW9_PHY(NPROMM,NFLEVG)            ! for AROME Physics
REAL(KIND=JPRB) :: ZPRE9_PHY(NPROMM9,0:NFLEVG)       ! true pressure for physics (/= ZPRE9 in NH, = in H)
REAL(KIND=JPRB) :: ZPRE9F_PHY(NPROMM9,NFLEVG)        ! true pressure for physics (/= ZPRE9F in NH, = in H)
REAL(KIND=JPRB) :: ZPREHYD9F_PHY(NPROMM9,NFLEVG)
REAL(KIND=JPRB) :: ZPREHYD9_PHY(NPROMM9,0:NFLEVG)
REAL(KIND=JPRB) :: ZXYB9_PHY(NPROMM9,NFLEVG,YYTXYB9_PHY%NDIM)
REAL(KIND=JPRB) :: ZPRE9(NPROMA,0:NFLEVG)            ! cf. PRE9 in CPG_GP
REAL(KIND=JPRB) :: ZPRE9F(NPROMA9,NFLEVG)            ! cf. PRE9F in CPG_GP
REAL(KIND=JPRB) :: ZNHPRE9F(NPROMNH9,NFLEVG)         ! cf. PNHPRE9F in CPG_GP
REAL(KIND=JPRB) :: ZNHPRE9H(NPROMNH9,0:NFLEVG)       ! cf. PNHPRE9H in CPG_GP
REAL(KIND=JPRB) :: ZXYB9(NPROMA9,NFLEVG,YYTXYB9%NDIM)! cf. PXYB9 in CPG_GP
REAL(KIND=JPRB) :: ZRCP9(NPROMA9,NFLEVG,YYTRCP9%NDIM)! cf. PRCP9 in CPG_GP
REAL(KIND=JPRB) :: ZPHI9(NPROMA9,0:NFLEVG)           ! cf. PHI9 in CPG_GP
REAL(KIND=JPRB) :: ZPHIF9(NPROMA9,NFLEVG)            ! cf. PHIF9 in CPG_GP
REAL(KIND=JPRB) :: ZGWFT9(NPROMA9,NFLEVG)            ! cf. PGWFT9 in CPG_GP
REAL(KIND=JPRB) :: ZGWT9(NPROMNH9,NFLEVG)            ! cf. PGWT9 in CPG_GP
REAL(KIND=JPRB) :: ZVCRSSA9F(NPROMVC9,NFLEVG)        ! cf. PVCRSSA9F in CPG_GP
REAL(KIND=JPRB) :: ZNHX9(NPROMA9,NFLEVG)             ! cf. PNHXT9 in CPG_GP
! - other quantities.
REAL(KIND=JPRB) :: ZGPAR(NPROMM,NGPAR+1)             ! cf. PGPAR in CPG_GP
REAL(KIND=JPRB) :: ZSLBUF1AU(NPROMA,NFLDSLB1)        ! local version of SLBUF1
REAL(KIND=JPRB) :: ZLSM(NPROMA)                      ! cf. PLSM in CPG_DYN
REAL(KIND=JPRB) :: ZTSOL(NPROMA)                     ! cf. PTSOL in CPG_DYN

INTEGER(KIND=JPIM) :: IDDHI(NPROMA)                  ! cf. KDDHI in CPG_GP

INTEGER(KIND=JPIM) :: JROF, JFLD
INTEGER(KIND=JPIM) :: IEND, IENDC, IST, ISTC
INTEGER(KIND=JPIM) :: IBL
INTEGER(KIND=JPIM) :: ICEND, ICENDE
INTEGER(KIND=JPIM) :: IGL1, IGL2, IGL3, IGL4
INTEGER(KIND=JPIM) :: IOFF
INTEGER(KIND=JPIM) :: ISTGLO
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

!     ------------------------------------------------------------------

!*       3.    READ BUFFERS, COMPUTE AUXILIARY QUANTITIES.
!              -------------------------------------------

ZGPAR(:,:)=0.0_JPRB

IGL1=1
IGL2=NDGENL
IST=1
ISTC=1

IOFF=KSTGLO
ISTGLO=KSTGLO
IBL=(KSTGLO-1)/NPROMA+1
ICEND=MIN(NPROMA,KGPCOMP-KSTGLO+1)
ICENDE=MIN(NPROMA,NGPTOT-KSTGLO+1)
IEND=ICEND
IENDC=ICENDE

CALL CPG_GP(&
 !---------------------------------------------------------------------
 ! - INPUT .
 & LD_DFISTEP,IST,IEND,ISTC,IENDC,IBL,ISTGLO,LDFSTEP,LDDIAB,PDT,PTE, &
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
    DO JROF=ISTGLO,MIN(ISTGLO-1+NPROMA,KGPCOMP)
      ZSLBUF1AU(JROF-ISTGLO+1,JFLD)= 0.0_JPRB
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!*       4.2    Sets-up some quantities for DDH.
!               A subset of these quantities may be modified by the MF-physics.

IF (LSDDH.AND. NCURRENT_ITER == 0 .AND. NPHYINT == 0) THEN
  CALL GPINIDDH(IST,IEND,IDDHI,ZDHSF,ZDHCV,ZNEB,ZCLCT,ISTGLO)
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

  CALL MF_PHYS_PREP( &
   & IST,IEND,YDOROG%OROG, &
   & PGMV,ZRCP0(1,1,YYTRCP0%M_R),ZRCP9(1,1,YYTRCP9%M_CP), &
   & ZGWFT0,ZGWFT9,ZGWFL,ZGWFM, &
   & ZNHPRE0F,ZNHPRE9F,ZNHPRE0H,ZNHPRE9H, &
   & ZPRE0F,ZPRE9F,ZPRE0,ZPRE9, &
   & ZXYB0,ZXYB9, &
   & ZW0_PHY,ZW9_PHY,ZW0L_PHY,ZW0M_PHY,ZPRE0F_PHY,ZPRE9F_PHY,ZPRE0_PHY,ZPRE9_PHY,&
   & ZPREHYD0F_PHY,ZPREHYD9F_PHY,ZPREHYD0_PHY,ZPREHYD9_PHY, &
   & ZXYB0_PHY,ZXYB9_PHY)

  CALL MF_PHYS &
   & (IBL,KGPCOMP,IST,IEND,IGL1,IGL2,IGL3,IGL4,IOFF,ISTGLO, &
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
   & PFORCEU,PFORCEV,PFORCET,PFORCEQ, &
   & PGP2DSPP, &
   & ZCTY0, &
   & ZSLBUF1AU,PB2,&
   & PGMVT1,PGMVT1S,PGFLT1, &
   & PSP_SB,PSP_SG,PSP_RR,&
   & PSD_VF,PSD_VP,PSD_VV,PSD_VH, &
   & PSD_VA,PSD_VC,PSD_VD,PSD_SFL,PSD_SFO,&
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
   & ZFCQRNG, ZFCQSNG, ZDIAGH)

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
  CALL CPG_PT_ULP(IST,IEND,LLGET,NFLSA,NFLEN, &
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
  CALL CPG_DIA(IST,IEND,ISTC,IENDC,ISTGLO,IDDHI, &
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
   & ZFCQRNG,ZFCQSNG,ZDIAGH, &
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

CALL CPG_DYN( &
 !---------------------------------------------------------------------
 ! - INPUT .
 & IST,IEND,ISTGLO,PBETADT,PDT, &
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
 & PGFLPC,ZGWS,PGMV,PGMVS, &
 & ZSLBUF1AU,PB2,PGMVT1,PGMVT1S,PGFLT1,PGMVTNDSI_DDH)

!*       5.2   Update PB1.

IF (LDUSEPB1) THEN
  DO JFLD=1,NFLDSLB1
    DO JROF=ISTGLO,MIN(ISTGLO-1+NPROMA,KGPCOMP)
      PB1(YDSL%NSLCORE(JROF),JFLD)=ZSLBUF1AU(JROF-ISTGLO+1,JFLD)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!*       6.    FINAL PART OF NON-LAGGED GRID-POINT COMPUTATIONS.
!              -------------------------------------------------

CALL CPG_END( &
 !---------------------------------------------------------------------
 ! - INPUT .
 & IST,IEND,ISTC,IENDC,IBL,ISTGLO,LDCONFX,LDDIAB, &
 & YDGSGEOM%GM,ZQS,PSP_RR,PSP_SG, &
 !---------------------------------------------------------------------
 ! - INPUT/OUTPUT .
 & PGFL,ZGPAR,PGMV,PGMVS)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CPG',1,ZHOOK_HANDLE)
END SUBROUTINE CPG
