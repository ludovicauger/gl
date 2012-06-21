#ifdef RS6K
@PROCESS NOCHECK
#endif
SUBROUTINE CPG_GP( &
 !---------------------------------------------------------------------
 ! - INPUT .
 & KST,KEND,KSTC,KENDC,KPCT,KSTGLO, &
 & LDLFSTEP,LDLDIAB,LDLSLPHY,LDLADNMI, &
 & PTE, &
 & PGM,PGNORDL,PGNORDM,PRCORI,PRCORIC, &
 & PGNORDLCL,PGNORDMCL,PGNORDMCM, &
 & PRATATX,PRATATH,POROG, &
 & POROGL_RE,POROGM_RE,POROGLL_RE,POROGMM_RE,POROGLM_RE, &
 !---------------------------------------------------------------------
 ! - INPUT/OUTPUT .
 & PGFL, &
 & PGMV,PGMVS, &
 !---------------------------------------------------------------------
 ! - OUTPUT .
 & PVMX, &
 & POROGL,POROGM, &
 & PRE0,PRE0L,PRE0M,PRE0F,PNHPRE0F,PNHPRE0H, &
 & PDELP0,PRDELP0,PLNPR0,PALPH0, &
 & PLHU0,PLHV0, &
 & PHI0,PHIF0,PHI0FL,PHI0FM, &
 & PCP0,PR0,PRTGR0, &
 & PKAP0,PRRED0, &
 & PEVEL0,PVVEL0,PGWFT0,PSDVBC0,PKENE0, &
 & PSGRTL,PSGRTM,PGPHL,PGPHM,&
 & PSDIV0,PDIVP0,PSDFI0,&
 & PRT0L,PRT0M,PWW0, &
 & PVCRSSA0F,PVCRSSA0FL,PVCRSSA0FM, &
 & PVCRSSA0H,PVCASRS0F,PVCASRS0H, &
 & PVCTS0F,PVCMUS0F,PVCW0F, &
 & PRE9,PRE9F,PNHPRE9F,PNHPRE9H,&
 & PDELP9,PRDELP9,PLNPR9,PALPH9, &
 & PHI9,PHIF9,PCP9,PR9,PGWFT9, &
 & PVCRSSA9F, &
 & PGP,PGPAR,PSTOBUF,PGPNH,PGP1,&
 & PB2, &
 & PGMVT1,PGMVT1S,PGFLT1, &
 & PKOZO,&
 & PQS,PQICE,PQLI, &
 & PTNDPD,PTNDVD,PTNDGW,P3DIVG,PD3Y0,PD3Y9,PDBBC,PRDPHI,PGWT0,PGWT9,PGWS,&
 & PNHXT0,PNHXT9,PQCHA0L,PQCHA0M,&
 !---------------------------------------------------------------------
 ! - INPUT-TEST .
 & CDLOCK)  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   ,NPROMM   ,NPROMNH  ,&
 & NPROMVC  ,NFGPNH    
USE YOMCT0   , ONLY : LSLAG    ,LTWOTL   ,LSPRT    ,LNHDYN   ,LVERCOR  ,&
 & LRUBC , LPC_OLD, LPC_FULL ,LTENC    ,LRPLANE, LSFORC
USE YOMCT3   , ONLY : NSTEP
USE YOMCST   , ONLY : RD       ,RV
USE YOMDYN   , ONLY : LADVFW   ,LPC_XIDT ,NCURRENT_ITER
USE YOMDYNA  , ONLY : NVDVAR   ,LGWADV   ,LRDBBC
USE YOMGEM   , ONLY : VBH      ,VAH      ,VC       ,VDELB    ,RSTRET  
USE YOMSC2   , ONLY : NFLDSLB2
USE YOMGPPB  , ONLY : GPPBUF   ,GPARBUF
USE YOM_YGFL , ONLY : YGFL, YQ, YL, YI,YR, YS, YG, YO3,YA, YFORC
USE YOMGNHB  , ONLY : GPNHBUF
USE YOMNUD   , ONLY : NFNUDG   ,LNUDG
USE YOMSNU   , ONLY : XPNUDG
USE YOMIOPNH , ONLY : LTRAJNH  ,NG3NH95
USE YOMMASS  , ONLY : LMASCOR
USE YOMSIMPHL, ONLY : LSIMPH
USE YOEPHY   , ONLY : LEO3CH
USE YOPHLC   , ONLY : LSPHLC
USE YOMPHY   , ONLY : LCONDWT  ,LPROCLD  
USE YOMDPHY  , ONLY : NGP      ,NGPP     ,NCSS     ,NVCLIS   ,NTOZ1D   ,&
 & NTOZ2D   ,NTOZ3D  
USE YOMCVER  , ONLY : LVERTFE
USE YOMPONG  , ONLY : NSPONGE
USE PTRGP0   , ONLY : MGP0     ,MTSLNU0  ,MQLINU0  ,MFSNNU0  ,MTRENU0  ,&
 & MWRENU0  
USE PTRGP9   , ONLY : MGP9
USE PTRGPD   , ONLY : MVFZ0F   ,MVFALBF  ,MVFEMISF ,MVFITM   ,MVVIVEG  ,&
 & MVVD2    ,MVVZ0H   ,MVUST  
USE PTRSLB2  , ONLY : MSLB2VVEL,MSLB2VCVWEI
USE PTRGPNH  , ONLY : MGPNH_Y  ,MGPNH_GL ,MGPNH_GM ,MGPNH_RR ,MGPNH_WW
USE YOMGMV   , ONLY : YT0,YT9,YT1,NDIMGMV,NDIMGMVS
USE YOMARPHY , ONLY : LMPA, LMSE
USE YOMARAR  , ONLY : NGPAR
USE YOMLSFORC, ONLY : LSW_FRC

#ifdef DOC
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

!**   Interface.
!     ----------
!        *CALL* *CPG_GP(...)*

!        Explicit arguments :
!        --------------------

!     INPUT:
!     ------
!        KST       : first element of work.
!        KEND      : last element of work.
!        KSTC,KENDC: the same as KST,KEND but including zone C for ALADIN.
!        KPCT      : packet number.
!        KSTGLO    : global offset.
!        LDLFSTEP  : .T.: first time-step?
!        LDLDIAB   : .T. if complete physics is activated and predictor step.
!        LDLSLPHY  : .T.: split physics activated.
!        LDLADNMI  : .T. if adiabatic NNMI iteration.
!        PTE       : 1. or 0. according to different configurations.
!        PGM       : mapping factor.
!        PGNORDL   : zonal component ("Gnordl") of the unit vector
!                    directed towards the true North pole.
!        PGNORDM   : meridian component ("Gnordm") of the unit vector
!                    directed towards the true North pole.
!        PRCORI    : f = 2 Omega sin(theta).
!        PRCORIC   : 2 Omega cos(theta).
!        PGNORDLCL : zonal component of "rssavnabla (Gnordl cos(theta))".
!        PGNORDMCL : zonal component of "rssavnabla (Gnordm cos(theta))".
!        PGNORDMCM : meridian component of "rssavnabla (Gnordm cos(theta))".
!        PRATATX   : spherical geometry: zero
!                    plane geometry: 2 S (sin(theta) - K_L)/(a cos(theta))
!                    Used for curvature terms.
!        PRATATH   : spherical geometry: 2 tan(theta_bne)/a
!                    (theta_bne = tilted but not stretched sphere latitude)
!                    plane geometry: 2 C (sin(theta) - K_L)/(a cos(theta))
!                    Used for curvature terms.
!        POROG     : surface orography.
!        POROGL_RE : zonal component of "vnabla'(surf orography)"
!        POROGM_RE : meridian component of "vnabla'(surf orography)"
!        POROGLL_RE: second order zonal reduced der. of the orography.
!        POROGMM_RE: second order merid reduced der. of the orography.
!        POROGLM_RE: second order crossed reduced der. of the orography.

!     INPUT/OUTPUT:
!     -------------
!        PGFL      : unified_treatment grid-point fields at t
!        PGMV      : upper air GMV variables at time t and t-dt.
!        PGMVS     : surface GMV variables at time t and t-dt.

!     OUTPUT:
!     -------
!        PVMX      : max of | |horizontal wind|/rs |.
!        POROGL    : zonal component of "rssavnabla(surf orography)"
!        POROGM    : meridian component of "rssavnabla(surf orography)"
!        PRE0      : hydrostatic pressure "prehyd" on interlayers at time t.
!        PRE0L     : zonal component of "rssavnabla prehyds" at t.
!        PRE0M     : meridian component of "rssavnabla prehyds" at t.
!        PRE0F     : hydrostatic pressure "prehyd" on layers at time t.
!        PNHPRE0F  : "pre" at full levels (time t).
!        PNHPRE0H  : "pre" at half levels (time t).
!        PDELP0    : hydrostatic pressure depth of layers at t.
!        PRDELP0   : 1/(hydrostatic pressure depth of layers) at t.
!        PLNPR0    : "delta" on layers at time t.
!        PALPH0    : "alpha" on layers at time t.
!        PLHU0     : zonal wind time t on interlayers.
!        PLHV0     : meridian wind time t on interlayers.
!        PHI0      : geopotential height "gz" at t on interlayers.
!        PHIF0     : geopotential height "gz" at t on layers.
!        PHI0FL    : zonal component of "rssavnabla (gz)" at t on layers.
!        PHI0FM    : meridian component of "rssavnabla (gz)" at t on layers.
!        PCP0      : "cp" at t.
!        PR0       : air constant "R" at t.
!        PRTGR0    : scalar ratio of vectors "(rssavnabla prehyd)/prehyd" at t.
!        PKAP0     : "kappa = R/cp" at t.
!        PRRED0    : reduced gas constant by (1.+Prond) in NH at t.
!        PEVEL0    : "etadot d prehyd / d eta" at t.
!                    On interlayers (resp. layers) if LVERTFE=F (resp. T).
!        PVVEL0    : "omega/prehyd" on layers at t.
!        PGWFT0    : [gw] at full layers at t.
!        PSDVBC0   : vertical integral of divergence computed in "gpcty",
!                    including the "lrubc" and "delta m=1" contributions
!                    of "etadot d prehyd / d eta".
!        PKENE0    : kinetic energy at t.
!        PSGRTL    : semi-reduced zonal component of the pressure force grad.
!        PSGRTM    : semi-reduced merid. component of the pressure force grad.
!        PGPHL     : semi-reduced zonal component of "gz" gradient
!                    on interlayers (cf. PHIHL in GPGRGEO (time t)).
!        PGPHM     : semi-reduced meridian component of "gz" gradient
!                    on interlayers (cf. PHIHM in GPGRGEO (time t)).
!        PSDIV0    : vertical integral of divergence without
!                   "lrubc" and "delta m=1" contributions.
!        PDIVP0    : "rssavnabla( (rs/a) * vec(V) * (Delta prehyd) )" on layers
!        PSDFI0    : vertical integral of divergence with
!                    "lrubc" and with "delta m=1" contributions
!                    for "etadot d prehyd / d eta", and with the
!                    physics of "delta m=1".
!        PRT0L     : zonal component of "rssavnabla RT" on layers.
!        PRT0M     : meridian component of "rssavnabla RT" on layers.
!        PWW0      : weights to compute (U,V) on interlayers.
!        PVCRSSA0F : "rs/a" on layers at t.
!        PVCRSSA0FL: zonal component of "rssavnabla (rs/a)" on layers at t.
!        PVCRSSA0FM: meridian component of "rssavnabla (rs/a)" on layers at t.
!        PVCRSSA0H : "rs/a" on interlayers at t.
!        PVCASRS0F : "a/rs" on layers at t.
!        PVCASRS0H : "a/rs" on interlayers at t.
!        PVCTS0F   : reference temperature "Ts" at t on layers.
!        PVCMUS0F  : "mu_s" on layers.
!        PVCW0F    : pseudo-vertical velocity " W = Drs/Dt " on layers at t.
!        PRE9      : hydrostatic pressure "prehyd" on interlayers at t-dt.
!        PRE9F     : hydrostatic pressure "prehyd" on layers at time t-dt.
!        PNHPRE9F  : "pre" at full levels (time t-dt).
!        PNHPRE9H  : "pre" at half levels (time t-dt).
!        PDELP9    : hydrostatic pressure depth of layers at t-dt.
!        PRDELP9   : 1/(hydrostatic pressure depth of layers) at t-dt.
!        PLNPR9    : "delta" on layers at time t-dt.
!        PALPH9    : "alpha" on layers at time t-dt.
!        PHI9      : geopotential height "gz" at t-dt on interlayers.
!        PHIF9     : geopotential height "gz" at t-dt on layers.
!        PCP9      : "cp" at t-dt.
!        PR9       : air constant "R" at t-dt.
!        PGWFT9    : [gw] at full layers at t-dt.
!        PVCRSSA9F : "rs/a" on layers at t-dt.
!        PGP       : surface fields.
!        PGPAR     : surface fields for AROME.
!        PSTOBUF   : auxiliary buffer to store surface hydrostatic pressure.
!        PGPNH     : buffer containing some fields used only in the NH model.
!        PGP1      : surface fields at t+dt.
!        PB2       : "SLB2" buffer.
!        PGMVT1    : upper air GMV variables at t+dt.
!        PGMVT1S   : surface GMV variables at t+dt.
!        PGFLT1    : GFL variables at t+dt.
!        PKOZO     : fields for photochemistery of ozon.
!        PQS       : specific humidity at surface level.
!        PQICE     : specific humidity of solid water for radiation.
!        PQLI      : specific humidity of liquid water for radiation.
!        PTNDPD    : [D(pressure departure variable)/Dt]_adiab
!        PTNDVD    : [D(vertical divergence variable)/Dt]_adiab
!        PTNDGW    : [D(gw)/Dt]_adiab
!        P3DIVG    : D3 at t (full levels).
!        PD3Y0     : term 'Y' at t.
!        PD3Y9     : term 'Y' at t-dt.
!        PDBBC     : [D(gw)_surf/Dt]_adiab.
!        PRDPHI    : (RT prehyd [Delta log(prehyd)])/pre at t.
!        PGWT0     : [gw] at t (half levels).
!        PGWT9     : [gw] at t-dt (half levels).
!        PGWS      : [gw]_surf at t.
!        PNHXT0    : term 'X' at t.
!        PNHXT9    : term 'X' at t-dt.
!        PQCHA0L   : zonal comp grad(log(pre/prehyd)).
!        PQCHA0M   : merid comp grad(log(pre/prehyd)).


!     INPUT-TEST:
!     -----------
!        CDLOCK    : contains the name of the current subroutine;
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
!        ARPEGE documentation vol 2 ch 1 and vol 3 ch 6

!     Author.
!     -------
!        K. YESSAD, after parts 1, 2 and 3 of old CPG. 

! Modifications
! -------------
!   Original : 01-08-16
!   01-11-15 : C. Fischer - NPDVAR becomes IPDVAR before merge to CY24R4
!   01-12-11 : C. Fischer - NPDVAR reappears
!   04 JAN 2002: K.YESSAD - pruning; thin layer hyp relaxation for SL.
!   03-2002      J.Vivoda : - nonlinear model calculation organized according 
!                             time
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
!      Jan-2004 K. YESSAD  split GPSPV into GPSPV + GPMPFC_GMVS;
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
!   06-Mar-2006 R. Zaaboul Add LMSE when reading PGPAR for Arome
!   06-Jun-2006 S. Malardel: add vertical velocity forcing (CALL GPCTY_FORC)
! End Modifications
!------------------------------------------------------------------
#endif

IMPLICIT NONE

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTC 
INTEGER(KIND=JPIM),INTENT(IN)    :: KENDC 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPCT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTGLO 
LOGICAL           ,INTENT(IN)    :: LDLFSTEP 
LOGICAL           ,INTENT(IN)    :: LDLDIAB 
LOGICAL           ,INTENT(IN)    :: LDLSLPHY 
LOGICAL           ,INTENT(IN)    :: LDLADNMI 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTE 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDL(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCORI(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCORIC(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDLCL(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDMCL(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDMCM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRATATX(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRATATH(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROG(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGL_RE(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGM_RE(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGLL_RE(NPROMNH) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGMM_RE(NPROMNH) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGLM_RE(NPROMNH) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFL(NPROMA,NFLEVG,YGFL%NDIM) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV(NPROMA,NFLEVG,NDIMGMV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVS(NPROMA,NDIMGMVS) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVMX(NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: POROGL(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: POROGM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRE0(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRE0L(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRE0M(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRE0F(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PNHPRE0F(NPROMNH,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PNHPRE0H(NPROMNH,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDELP0(NPROMA,0:NFLEVG+1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRDELP0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLNPR0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PALPH0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLHU0(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLHV0(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PHI0(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PHIF0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PHI0FL(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PHI0FM(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCP0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PR0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRTGR0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PKAP0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRRED0(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PEVEL0(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVVEL0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGWFT0(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSDVBC0(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PKENE0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSGRTL(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSGRTM(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGPHL(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGPHM(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSDIV0(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDIVP0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSDFI0(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRT0L(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRT0M(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PWW0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVCRSSA0F(NPROMVC,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVCRSSA0FL(NPROMVC,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVCRSSA0FM(NPROMVC,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVCRSSA0H(NPROMVC,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVCASRS0F(NPROMVC,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVCASRS0H(NPROMVC,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVCTS0F(NPROMVC,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVCMUS0F(NPROMVC,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVCW0F(NPROMVC,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRE9(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRE9F(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PNHPRE9F(NPROMNH,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PNHPRE9H(NPROMNH,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDELP9(NPROMA,0:NFLEVG+1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRDELP9(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLNPR9(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PALPH9(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PHI9(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PHIF9(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCP9(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PR9(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGWFT9(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVCRSSA9F(NPROMVC,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGP(NPROMA,NGP) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGPAR(NPROMA,NGPAR)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSTOBUF(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGPNH(NPROMA,NFGPNH) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGP1(NPROMM,NGPP) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PB2(NPROMA,NFLDSLB2) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGMVT1(NPROMA,NFLEVG,YT1%NDIM) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGMVT1S(NPROMA,YT1%NDIMS) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGFLT1(NPROMA,NFLEVG,YGFL%NDIM1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PKOZO(NPROMA,NFLEVG*NVCLIS+1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQS(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQICE(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQLI(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTNDPD(NPROMNH,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTNDVD(NPROMNH,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTNDGW(NPROMNH,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P3DIVG(NPROMNH,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PD3Y0(NPROMNH,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PD3Y9(NPROMNH,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDBBC(NPROMNH)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRDPHI(NPROMNH,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGWT0(NPROMA,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGWT9(NPROMA,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGWS(NPROMNH)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PNHXT0(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PNHXT9(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQCHA0L(NPROMNH,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQCHA0M(NPROMNH,NFLEVG)
CHARACTER(LEN=6)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IFLAG, IFLD0, IFLD9, IITFIELDS, INHFIELDS
INTEGER(KIND=JPIM) :: JFLD, JLEV, JROF
LOGICAL :: LLSTR
LOGICAL :: LLDER
LOGICAL :: LLGWF0,LLGWF9

!     ==== SPECIFIC "LVERCOR=T" QUANTITIES ===
!     ==== COMPUTED IN GPVC... ROUTINES ======
REAL(KIND=JPRB) :: ZVCMUS0FL(NPROMVC,NFLEVG) ! zonal comp of "rssavnabla mu_s"
!                                              on layers.
REAL(KIND=JPRB) :: ZVCMUS0FM(NPROMVC,NFLEVG) ! merid comp of "rssavnabla mu_s"
!                                              on layers.
REAL(KIND=JPRB) :: ZVCTS0FL(NPROMVC,NFLEVG)  ! zonal comp of "rssavnabla Ts"
!                                              on layers.
REAL(KIND=JPRB) :: ZVCTS0FM(NPROMVC,NFLEVG)  ! merid comp of "rssavnabla Ts"
!                                              on layers.
REAL(KIND=JPRB) :: ZVCRSSA9H(NPROMVC,0:NFLEVG)!"rs/a" on interlayers at t-dt.
REAL(KIND=JPRB) :: ZVCASRS9H(NPROMVC,0:NFLEVG)!"a/rs" on interlayers at t-dt.
!    ==== MISCELLANEOUS ======================
REAL(KIND=JPRB) :: ZALPH0L(NPROMA,NFLEVG)    ! cf. PALPHL in GPGRXYB (time t).
REAL(KIND=JPRB) :: ZALPH0M(NPROMA,NFLEVG)    ! cf. PALPHM in GPGRXYB (time t).
REAL(KIND=JPRB) :: ZALPHPL0L(NPROMA,NFLEVG)  ! cf. PALPHPLL in GPGRXYB (time t)
REAL(KIND=JPRB) :: ZALPHPL0M(NPROMA,NFLEVG)  ! cf. PALPHPLM in GPGRXYB (time t)
REAL(KIND=JPRB) :: ZLNPR0L(NPROMA,NFLEVG)    ! cf. PLNPRL in GPGRXYB (time t).
REAL(KIND=JPRB) :: ZLNPR0M(NPROMA,NFLEVG)    ! cf. PLNPRM in GPGRXYB (time t).
REAL(KIND=JPRB) :: ZNHPRE0L(NPROMNH,NFLEVG)  ! zon comp of "rssavnabla pre"
!                                              on layer (t).
REAL(KIND=JPRB) :: ZNHPRE0M(NPROMNH,NFLEVG)  ! mer comp of "rssavnabla pre"
!                                              on layer (t).
REAL(KIND=JPRB) :: ZRNHPPI0(NPROMA,NFLEVG)   ! "prehyd/pre" on layers (time t).
REAL(KIND=JPRB) :: ZRNHPPI9(NPROMA,NFLEVG)   ! "prehyd/pre" on layers (t-dt).
REAL(KIND=JPRB) :: ZPRE9L(NPROMA)            ! zonal comp of
!                                              "rssavnabla prehyds" at t-dt
REAL(KIND=JPRB) :: ZPRE9M(NPROMA)            ! merid comp of
!                                              "rssavnabla prehyds" at t-dt
REAL(KIND=JPRB) :: ZRPRE0(NPROMA,NFLEVG)     ! cf. PRPRES in GPXYB (time t).
REAL(KIND=JPRB) :: ZRPRE0F(NPROMA,NFLEVG)    ! cf. PRPREF in GPCTY (time t).
REAL(KIND=JPRB) :: ZRPRE9(NPROMA,NFLEVG)     ! cf. PRPRES in GPXYB (time t-dt).
REAL(KIND=JPRB) :: ZRPP0(NPROMA,NFLEVG)      ! cf. PRPP in GPCTY (time t).
REAL(KIND=JPRB) :: ZRPP9(NPROMA,NFLEVG)      ! cf. PRPP in GPCTY (time t-dt).
REAL(KIND=JPRB) :: ZRRED9(NPROMNH,NFLEVG)    ! "R/(1.+Prond)" in NH at t-dt.
REAL(KIND=JPRB) :: ZRTGR9(NPROMA,NFLEVG)     ! cf. PRTGR in GPXYB (time t-dt).
REAL(KIND=JPRB) :: ZRT0(NPROMA,NFLEVG)       ! "RT" on layers (time t).
REAL(KIND=JPRB) :: ZNHPPI0(NPROMA,NFLEVG)    ! "pre/prehyd" on layers (time t).
REAL(KIND=JPRB) :: ZNHPPI9(NPROMNH,NFLEVG)   ! "pre/prehyd" on layers (t-dt).
REAL(KIND=JPRB) :: ZRTR0(NPROMNH,NFLEVG)     ! PRRED0*"T" at t.
REAL(KIND=JPRB) :: ZLHU9(NPROMA,0:NFLEVG)    ! zonal wind time t-dt at half lay
REAL(KIND=JPRB) :: ZLHV9(NPROMA,0:NFLEVG)    ! merid wind time t-dt at half lay

REAL(KIND=JPRB) :: ZPDEP0(NPROMNH,NFLEVG)    ! "pre-prehyd" on layers (time t).
REAL(KIND=JPRB) :: ZPDEP9(NPROMNH,NFLEVG)    ! "pre-prehyd" on layers (t-dt).
REAL(KIND=JPRB) :: ZDELNHPRE0(NPROMNH,NFLEVG)! "Delta pre" on layers (time t).
REAL(KIND=JPRB) :: ZDELNHPRE9(NPROMNH,NFLEVG)! "Delta pre" on layers (t-dt).
REAL(KIND=JPRB) :: ZLNNHPREF0L(NPROMNH,NFLEVG)! zon cmp grad(PNHPRE0F)/PNHPRE0F
REAL(KIND=JPRB) :: ZLNNHPREF0M(NPROMNH,NFLEVG)! mer cmp grad(PNHPRE0F)/PNHPRE0F
REAL(KIND=JPRB) :: ZDVER0(NPROMA,NFLEVG)     ! dver (time t)
REAL(KIND=JPRB) :: ZDVER0L(NPROMNH,NFLEVG)   ! zonal comp grad(dver) (time t)
REAL(KIND=JPRB) :: ZDVER0M(NPROMNH,NFLEVG)   ! merid comp grad(dver) (time t)
REAL(KIND=JPRB) :: ZDVER9(NPROMA,NFLEVG)     ! dver (time t-dt)

REAL(KIND=JPRB) :: ZUS0(NPROMA)              ! U_surf (time t).
REAL(KIND=JPRB) :: ZVS0(NPROMA)              ! V_surf (time t).
REAL(KIND=JPRB) :: ZUS0_L(NPROMNH)           ! zonal comp grad(U_surf) (time t)
REAL(KIND=JPRB) :: ZVS0_L(NPROMNH)           ! zonal comp grad(V_surf) (time t)
REAL(KIND=JPRB) :: ZUS0_M(NPROMNH)           ! merid comp grad(U_surf) (time t)
REAL(KIND=JPRB) :: ZVS0_M(NPROMNH)           ! merid comp grad(V_surf) (time t)
REAL(KIND=JPRB) :: ZUS9(NPROMA)              ! U_surf (time t-dt).
REAL(KIND=JPRB) :: ZVS9(NPROMA)              ! V_surf (time t-dt).
REAL(KIND=JPRB) :: ZSGRTSL(NPROMNH)          ! cf. PSGRTL but at the surface
REAL(KIND=JPRB) :: ZSGRTSM(NPROMNH)          ! cf. PSGRTM but at the surface

REAL(KIND=JPRB) :: ZGWFL(NPROMNH,NFLEVG)     ! zonal comp grad(gw) at full lay
REAL(KIND=JPRB) :: ZGWFM(NPROMNH,NFLEVG)     ! merid comp grad(gw) at full lay
REAL(KIND=JPRB) :: ZGWHL(NPROMNH,0:NFLEVG)   ! zonal comp grad(gw) at half lay
REAL(KIND=JPRB) :: ZGWHM(NPROMNH,0:NFLEVG)   ! merid comp grad(gw) at half lay

REAL(KIND=JPRB) :: ZOROGLL(NPROMNH)          ! M**2 * POROGLL_RE
REAL(KIND=JPRB) :: ZOROGMM(NPROMNH)          ! M**2 * POROGMM_RE
REAL(KIND=JPRB) :: ZOROGLM(NPROMNH)          ! M**2 * POROGLM_RE

REAL(KIND=JPRB) :: ZTNDUS(NPROMNH)           ! U comp of [DV/Dt]_surf 
REAL(KIND=JPRB) :: ZTNDVS(NPROMNH)           ! V comp of [DV/Dt]_surf 

REAL(KIND=JPRB) :: ZDUM(NPROMNH)

REAL(KIND=JPRB) :: ZEPS
REAL(KIND=JPRB) :: ZEPS2
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "gnhd3.intfb.h"
#include "gnhgrgw.intfb.h"
#include "gnhgrpre.intfb.h"
#include "gnhpre.intfb.h"
#include "gnhpreh.intfb.h"
#include "gnhy.intfb.h"
#include "gnh_tndlagadiab_gw.intfb.h"
#include "gnh_tndlagadiab_spd.intfb.h"
#include "gnh_tndlagadiab_svd.intfb.h"
#include "gnh_tndlagadiab_uvs.intfb.h"
#include "gpcty.intfb.h"
#include "gpgeo.intfb.h"
#include "gpgrgeo.intfb.h"
#include "gpgrp.intfb.h"
#include "gpgrvcmus.intfb.h"
#include "gpgrvcrs.intfb.h"
#include "gpgrxyb.intfb.h"
#include "gpgw.intfb.h"
#include "gphluv.intfb.h"
#include "gphlwi.intfb.h"
#include "gpinislb.intfb.h"
#include "gpinislb2vc.intfb.h"
#include "gpinozstdm.intfb.h"
#include "gpmpfc.intfb.h"
#include "gpmpfc_gmvs.intfb.h"
#include "gppref.intfb.h"
#include "gppreh.intfb.h"
#include "gprcp.intfb.h"
#include "gprt.intfb.h"
#include "gpspng.intfb.h"
#include "gpspv.intfb.h"
#include "gptenc.intfb.h"
#include "gptf2.intfb.h"
#include "gpuvs.intfb.h"
#include "gpvcmus.intfb.h"
#include "gpvcrs.intfb.h"
#include "gpvcts.intfb.h"
#include "gpvcw.intfb.h"
#include "gpxx.intfb.h"
#include "gpxyb.intfb.h"
#include "sc2rdg.intfb.h"
#include "updsst.intfb.h"
#include "writtrajm.intfb.h"
#include "wrnhtrajm.intfb.h"
#include "gpcty_forc.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPG_GP',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'CPG_GP') CALL ABOR1('CPG_GP: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       0.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

ZEPS=100.0_JPRB*TINY(1.0_JPRB)
ZEPS2=1.E-12_JPRB
LLSTR=(ABS(RSTRET-1.0_JPRB)>ZEPS)

!     ------------------------------------------------------------------

!*       1.    INTERFACE TO GLOBAL ARRAYS/WORK FILES.
!              --------------------------------------

IF ((NCURRENT_ITER == 0).OR.(NCURRENT_ITER > 0 .AND. LPC_FULL)) THEN

  IF( (NCURRENT_ITER > 0 .AND. LPC_FULL) .AND. LPC_XIDT )THEN
    ! JV restore M(t-dt) from ZGPNH  
    CALL SC2RDG(GPNHBUF,KPCT,KSTGLO,KSTC,KENDC,PGPNH)
  ENDIF

!*     1.1  TENDENCY COUPLING FOR SURFACE PRESSURE.

  IF (LTENC.AND..NOT.LTWOTL) THEN
    CALL ABOR1('CPG_GP: ABOR1 CALLED: LTENC.AND..NOT.LTWOTL')
  ENDIF
  IF (NSTEP > 0.AND.LTENC) THEN
    CALL GPTENC(KENDC,KSTGLO,PGMVS(1,YT0%MSP),&
     & PGMVS(1,YT0%MSPL),PGMVS(1,YT0%MSPM),&
     & PGMVS(1,YT9%MSP),PGMVS(1,YT9%MSPL),PGMVS(1,YT9%MSPM))  
  ENDIF                 

  IF (LCONDWT.AND.LPROCLD) THEN
    IF (LTWOTL) THEN
      DO JLEV=1,NFLEVG
        DO JROF=KST,KEND
          IF (PGFL(JROF,JLEV,YL%MP) < ZEPS2) PGFL(JROF,JLEV,YL%MP)=0.0_JPRB
          IF (PGFL(JROF,JLEV,YI%MP) < ZEPS2) PGFL(JROF,JLEV,YI%MP)=0.0_JPRB
          IF (PGFL(JROF,JLEV,YR%MP) < ZEPS2) PGFL(JROF,JLEV,YR%MP)=0.0_JPRB
          IF (PGFL(JROF,JLEV,YS%MP) < ZEPS2) PGFL(JROF,JLEV,YS%MP)=0.0_JPRB
        ENDDO
      ENDDO
    ELSE
      DO JLEV=1,NFLEVG
        DO JROF=KST,KEND
          IF (PGFL(JROF,JLEV,YL%MP9) < ZEPS2) PGFL(JROF,JLEV,YL%MP9)=0.0_JPRB
          IF (PGFL(JROF,JLEV,YI%MP9) < ZEPS2) PGFL(JROF,JLEV,YI%MP9)=0.0_JPRB
          IF (PGFL(JROF,JLEV,YR%MP9) < ZEPS2) PGFL(JROF,JLEV,YR%MP9)=0.0_JPRB
          IF (PGFL(JROF,JLEV,YS%MP9) < ZEPS2) PGFL(JROF,JLEV,YS%MP9)=0.0_JPRB
        ENDDO
      ENDDO
    ENDIF
  ENDIF

ENDIF

!*     1.4   SPONGE AT THE TOP OF THE MODEL (ACADEMIC SIMULATIONS).

IF ( NSPONGE > 0 ) THEN
  CALL GPSPNG(KST,KEND,&
   & POROGL_RE,POROGM_RE,&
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

!*     1.3   PART 2 OF TIME FILTER.

IF(NCURRENT_ITER == 0) THEN
  CALL GPTF2(&
   ! --- INPUT ---------------------------------------------------------
   & KST,KEND,LDLFSTEP,&
   ! --- INPUT for P.T0.; INPUT/OUTPUT for P.T9. -----------------------
   & PGMV,PGMVS,PGFL,&
   ! --- INPUT-TEST ----------------------------------------------------
   & 'GPTF2')  
ENDIF

!*     1.5   MAP FACTOR AND SURFACE PRESSURE VARIABLES.

POROGL(KST:KEND)=POROGL_RE(KST:KEND)*PGM(KST:KEND)
POROGM(KST:KEND)=POROGM_RE(KST:KEND)*PGM(KST:KEND)
IF(LNHDYN) THEN
  ZOROGLL(KST:KEND)=POROGLL_RE(KST:KEND)*PGM(KST:KEND)**2
  ZOROGMM(KST:KEND)=POROGMM_RE(KST:KEND)*PGM(KST:KEND)**2
  ZOROGLM(KST:KEND)=POROGLM_RE(KST:KEND)*PGM(KST:KEND)**2
ENDIF

IF(LLSTR) THEN

  IFLAG=0

  CALL GPMPFC(&
   ! --- INPUT ---------------------------------------------------------
   & KST,KEND,IFLAG,PGM,&
   ! --- INPUT/OUTPUT --------------------------------------------------
   & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MDIV),&
   & PGMV(1,1,YT0%MTL),PGMV(1,1,YT0%MTM),&
   & PGMV(1,1,YT0%MSPDL),PGMV(1,1,YT0%MSPDM),&
   & PGMV(1,1,YT0%MSVDL),PGMV(1,1,YT0%MSVDM),PGMV(1,1,YT0%MNHXL),&
   & PGMV(1,1,YT0%MNHXM),&
   & PGMV(1,1,YT9%MU)   ,PGMV(1,1,YT9%MV)   ,PGMV(1,1,YT9%MDIV),&
   & PGMV(1,1,YT9%MTL)  ,PGMV(1,1,YT9%MTM)  ,PGMV(1,1,YT9%MSPDL),&
   & PGMV(1,1,YT9%MSPDM),PGMV(1,1,YT9%MSVDL),PGMV(1,1,YT9%MSVDM),&
   & PGMV(1,1,YT0%MUL),PGMV(1,1,YT0%MVL),PGMV(1,1,YT0%MVOR),&
   & PGMV(1,1,YT9%MUL),PGMV(1,1,YT9%MVL),PGMV(1,1,YT9%MVOR),&
   & PGFL,&
   ! --- INPUT-TEST ----------------------------------------------------
   & 'GPMPFC')  

  CALL GPMPFC_GMVS(&
   ! --- INPUT ---------------------------------------------------------
   & KST,KEND,IFLAG,PGM,&
   ! --- INPUT/OUTPUT --------------------------------------------------
   & PGMVS(1,YT0%MSPL),PGMVS(1,YT0%MSPM),&
   & PGMVS(1,YT9%MSPL),PGMVS(1,YT9%MSPM),&
   ! --- INPUT-TEST ----------------------------------------------------
   & 'GPMPFC_GMVS')  

ENDIF

CALL GPSPV(LDLADNMI,.FALSE.,KST,KEND,&
 & PGMVS(1,YT0%MSP),PGMVS(1,YT0%MSPL),PGMVS(1,YT0%MSPM),&
 & PGMVS(1,YT9%MSP),PGMVS(1,YT9%MSPL),PGMVS(1,YT9%MSPM),&
 & PRE0,PRE0L,PRE0M,&
 & PRE9,ZPRE9L,ZPRE9M,&
 & 'GPSPV')  

IF (NCURRENT_ITER == 0) THEN 

!*     1.6   GET SURFACE VARIABLES.

  IF ((LDLDIAB.OR.LSPHLC.OR.LSIMPH.OR.LDLSLPHY).AND.(.NOT.LDLADNMI)) THEN
    CALL SC2RDG(GPPBUF,KPCT,KSTGLO,KSTC,KENDC,PGP)
    PQS(KST:KEND)=0.0_JPRB
    IF(LDLFSTEP) THEN
      DO JFLD=1,NGPP
        IFLD0=MGP0+JFLD-1
        IFLD9=MGP9+JFLD-1
        PGP(KST:KEND,IFLD9)=PGP(KST:KEND,IFLD0)
      ENDDO
    ENDIF
  ENDIF

  ! for AROME   
  IF ((LMPA.OR.LMSE).AND.NGPAR/=0) THEN
    CALL SC2RDG(GPARBUF,KPCT,KSTGLO,KSTC,KENDC,PGPAR)
  ENDIF

!*     1.7   SEMI-LAGRANGIAN MASS FIX.

! * Semi-Lagrangian mass fix, 
!   store data for now, 
!   call gavge after all calls to cpg complete and set XMSPT0.

  IF (LMASCOR) THEN
    DO JROF=KST,KEND
      PSTOBUF(JROF)=EXP(PGMVS(JROF,YT0%MSP))
    ENDDO
  ENDIF

!*     1.8   OZON PHYSICO-CHEMICAL PROPERTIES AND SUBGRID SURFACE TEMPERATURE.

  IF (LDLDIAB.AND.(.NOT.LDLADNMI)) THEN
    IF(NTOZ3D > 0.OR.NTOZ2D > 0.OR.NTOZ1D > 0.AND.(.NOT.LEO3CH)) THEN
      CALL GPINOZSTDM(KST,KEND,KSTGLO,PKOZO)
    ENDIF
  ENDIF

!*     1.9  NUDGING.

  IF(LNUDG)THEN
    CALL UPDSST(NPROMA,KST,KEND,NFNUDG,NCSS,&
     & XPNUDG,&
     & PGP(1,MVUST),&
     & PGP(1,MTRENU0),PGP(1,MTSLNU0),PGP(1,MWRENU0),&
     & PGP(1,MQLINU0),PGP(1,MFSNNU0),&
     & PGP(1,MVFITM) ,PGP(1,MVFALBF),PGP(1,MVFEMISF),&
     & PGP(1,MVFZ0F) ,PGP(1,MVVZ0H) ,PGP(1,MVVD2),&
     & PGP(1,MVVIVEG))  
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       2.    INTERFACE TO GLOBAL ARRAYS/WORK FILES.
!              --------------------------------------

!*     2.1   NHS ITERATION: BUFFER + TRAJECTORY.

IF (NCURRENT_ITER > 0 .AND. LPC_OLD) THEN

  ! * get PGPNH:
  CALL SC2RDG(GPNHBUF,KPCT,KSTGLO,KSTC,KENDC,PGPNH)

  IF (LTRAJNH) THEN
    ! * write trajectory:
    IITFIELDS=13*NFLEVG+1
    CALL WRITTRAJM(NSTEP,KST,KEND,KSTGLO,KPCT,IITFIELDS,&
     & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),PGMV(1,1,YT0%MSVD),&
     & PGPNH(1,MGPNH_Y),PGPNH(1,MGPNH_RR),&
     & PGPNH(1,MGPNH_GL),PGPNH(1,MGPNH_GM),PGPNH(1,MGPNH_WW),&
     & PGMV(1,1,YT0%MVOR),PGMV(1,1,YT0%MDIV),&
     & PGMV(1,1,YT0%MUL),PGMV(1,1,YT0%MVL),&
     & PGMVS(1,YT0%MSP))  
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       3.    INITIALISE AUXILIARY VARIABLES.
!              -------------------------------

! HERE CODE IS NOT CHANGED BUT IT IS ORGANIZED RATHER 
! ACCORDING TIME LEVEL THAN WHAT IS CALCULATED

!---------------------------------------------------
!      3.1   JV    TIME t0 CALCULATIONS
!---------------------------------------------------

!*     3.1.1 COMPUTE HALF-LAYER HYDROSTATIC PRESSURE.

CALL GPPREH(NPROMA,KST,KEND,NFLEVG,VAH,VBH,PRE0)

!*     3.1.2 COMPUTE AUXILIARY ARRAYS RELATED TO THE VERTICAL
!            AND FULL-LAYER HYDROSTATIC PRESSURE.

CALL GPXYB(NPROMA,KST,KEND,NFLEVG,VDELB,VC,&
 & PRE0,PDELP0(1,1),PRDELP0,PLNPR0,PALPH0,PRTGR0,&
 & ZRPRE0,ZRPP0)  
CALL GPPREF(NPROMA,KST,KEND,NFLEVG,VAH,VBH,PALPH0,PRE0,PRE0F)

IF ((NCURRENT_ITER == 0).OR.(NCURRENT_ITER > 0 .AND. LPC_FULL)) THEN

  IF(LVERTFE) THEN
    DO JLEV=1,NFLEVG
      DO JROF=KST,KEND
        ZRPRE0F(JROF,JLEV)=1.0_JPRB/PRE0F(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF
  CALL GPGRXYB(NPROMA,KST,KEND,NFLEVG,VC,VBH,&
   & PRE0L,PRE0M,PRDELP0,ZRPRE0,ZRPP0,PLNPR0,PALPH0,PRTGR0,&
   & ZLNPR0L,ZLNPR0M,ZALPH0L,ZALPH0M,ZALPHPL0L,ZALPHPL0M,&
   & 'GPGRXYB')  

!*     3.1.3 COMPUTE "R", "cp" AND "kappa".

  CALL GPRCP(NPROMA,KST,KEND,NFLEVG,PGFL=PGFL,PCP=PCP0,PR=PR0,PKAP=PKAP0)  

!*     3.1.4 COMPUTE QUANTITIES NECESSARY FOR OPTION LVERCOR=.T..

  IF (LVERCOR) THEN
    CALL GPVCTS(NPROMVC,KST,KEND,NFLEVG,&
     & PRTGR0,PRE0F,PRE0L,PRE0M,&
     & PVCTS0F,ZVCTS0FL,ZVCTS0FM,&
     & 'GPVCTS')  
    CALL GPVCRS(NPROMVC,KST,KEND,NFLEVG,&
     & PRE0F,PRE0,PVCRSSA0F,PVCRSSA0H,PVCASRS0F,PVCASRS0H,&
     & 'GPVCRS')  
    CALL GPGRVCRS(NPROMVC,KST,KEND,NFLEVG,&
     & PRTGR0,PRE0F,PRE0L,PRE0M,&
     & PVCRSSA0FL,PVCRSSA0FM,&
     & 'GPGRVCRS')   
    CALL GPVCMUS(NPROMVC,KST,KEND,NFLEVG,&
     & PRCORIC,PGNORDL,PGNORDM,PVCASRS0F,PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),&
     & PVCMUS0F,&
     & 'GPVCMUS')  
    CALL GPGRVCMUS(NPROMVC,KST,KEND,NFLEVG,&
     & PRCORIC,PGNORDL,PGNORDM,PGNORDLCL,PGNORDMCL,PGNORDMCM,PRATATH,PRATATX,&
     & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MUL),PGMV(1,1,YT0%MVL),&
     & PGMV(1,1,YT0%MDIV),PGMV(1,1,YT0%MVOR),&
     & PVCASRS0F,PVCRSSA0FL,PVCRSSA0FM,&
     & ZVCMUS0FL,ZVCMUS0FM,&
     & 'GPGRVCMUS')  
  ELSE
    PVCTS0F(1:NPROMVC,1:NFLEVG)=0.0_JPRB
    ZVCTS0FL(1:NPROMVC,1:NFLEVG)=0.0_JPRB
    ZVCTS0FM(1:NPROMVC,1:NFLEVG)=0.0_JPRB
    PVCRSSA0F(1:NPROMVC,1:NFLEVG)=1.0_JPRB
    PVCRSSA0FL(1:NPROMVC,1:NFLEVG)=0.0_JPRB
    PVCRSSA0FM(1:NPROMVC,1:NFLEVG)=0.0_JPRB
    PVCRSSA0H(1:NPROMVC,0:NFLEVG)=1.0_JPRB
    PVCASRS0F(1:NPROMVC,1:NFLEVG)=1.0_JPRB
    PVCASRS0H(1:NPROMVC,0:NFLEVG)=1.0_JPRB
    PVCMUS0F(1:NPROMVC,1:NFLEVG)=0.0_JPRB
    ZVCMUS0FL(1:NPROMVC,1:NFLEVG)=0.0_JPRB
    ZVCMUS0FM(1:NPROMVC,1:NFLEVG)=0.0_JPRB

  ENDIF

!*     3.1.5 COMPUTE QUANTITIES FOR NH MODEL.

  IF (LNHDYN) THEN

    CALL GNHPRE( &
     ! --- INPUT -------------------------------------------
     & NPROMA,NFLEVG,KST,KEND,PGMV(1,1,YT0%MSPD),PRE0F, &
     ! --- OUTPUT ------------------------------------------
     & PNHPRE0F,ZNHPPI0,ZRNHPPI0,ZPDEP0 &
     & )

    DO JLEV=1,NFLEVG
      PRRED0(KST:KEND,JLEV)=PR0(KST:KEND,JLEV)/ZNHPPI0(KST:KEND,JLEV)
      ZRTR0(KST:KEND,JLEV)=PRRED0(KST:KEND,JLEV)*PGMV(KST:KEND,JLEV,YT0%MT)
    ENDDO

    CALL GNHPREH( &
     ! --- INPUT -------------------------------------------
     & NPROMA,NFLEVG,KST,KEND,PGMV(1,1,YT0%MSPD),PRE0, &
     ! --- OUTPUT ------------------------------------------
     & PNHPRE0H,ZDELNHPRE0 &
     & )

    CALL GNHGRPRE( &
     ! --- INPUT -------------------------------------------
     & NPROMA,NFLEVG,KST,KEND,PRTGR0,PRE0L,PRE0M, &
     & PNHPRE0F,PGMV(1,1,YT0%MSPDL),PGMV(1,1,YT0%MSPDM), &
     ! --- OUTPUT ------------------------------------------
     & ZNHPRE0L,ZNHPRE0M,ZLNNHPREF0L,ZLNNHPREF0M,PQCHA0L,PQCHA0M &
     & )

  ELSE

    ZNHPPI0(1:NPROMA,1:NFLEVG)=1.0_JPRB
    ZRNHPPI0(1:NPROMA,1:NFLEVG)=1.0_JPRB
    ZNHPRE0L(1:NPROMNH,1:NFLEVG)=0.0_JPRB
    ZNHPRE0M(1:NPROMNH,1:NFLEVG)=0.0_JPRB

  ENDIF

!*     3.1.6 COMPUTATION OF SOME VERTICAL VELOCITIES.
!*           Solve continuity equation
!            Computation of the vertical velocities "etapt (d prehyd / d eta)"
!            "omega/prehyd" and "W".

  CALL GPCTY(LVERCOR,NPROMA,NPROMVC,KST,KEND,NFLEVG,VDELB,VBH,&
   & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),&
   & PGMV(1,1,YT0%MDIV),PGMV(1,1,YT0%MEDOT),LRUBC,&
   & PDELP0(1,1),PRDELP0,PLNPR0,PALPH0,PRTGR0,PRE0L,PRE0M,&
   & PVCRSSA0F,PVCRSSA0H,PVCASRS0F,PVCASRS0H,PVCRSSA0FL,PVCRSSA0FM,&
   & PEVEL0,PVVEL0,PSDIV0,PSDVBC0,PDIVP0,ZRPRE0F,&
   & 'GPCTY')  
  PSDFI0(KST:KEND,0:NFLEVG)=PSDVBC0(KST:KEND,0:NFLEVG)

  ! Overwrite PEVEL0 and PVVEL0 with large scale forced values in case of 1D model (SCUM)
  ! (in SCUM,  PEVEL0 and PVVEL0 = 0 in GPCTY)
  IF ( LSFORC .AND. LSW_FRC ) THEN 
    CALL GPCTY_FORC(KST, KEND, PGFL(1,1,YFORC(1)%MP), &
     & PRE0F, PGMV(1,1,YT0%MT), PR0, &
     & PEVEL0, PVVEL0)
  ENDIF

  IF (LVERCOR) THEN
    CALL GPVCW(NPROMVC,KST,KEND,NFLEVG,PVCTS0F,PVVEL0,PVCW0F,'GPVCW')
  ELSE
    PVCW0F(1:NPROMVC,1:NFLEVG)=0.0_JPRB
  ENDIF

!*     3.1.7 COMPUTES "RT" AND ITS GRADIENT.

  CALL GPRT(LSPRT,NPROMA,KST,KEND,NFLEVG,RD,RV,&
   & PR0,PGMV(1,1,YT0%MT),PGMV(1,1,YT0%MTL),PGMV(1,1,YT0%MTM),&
   & PGFL(1,1,YQ%MPL),PGFL(1,1,YQ%MPM),&
   & ZRT0,PRT0L,PRT0M,'GPRT')  

!*     3.1.8 COMPUTES THE GEOPOTENTIAL HEIGHT "gz" AND ITS GRADIENT.

  ! * "gz" on layers and interlayers.

  PHI0(KST:KEND,NFLEVG)=POROG(KST:KEND)

  IF(LNHDYN) THEN
    CALL GPGEO(NPROMA,KST,KEND,NFLEVG,PHI0,PHIF0,PGMV(1,1,YT0%MT),&
     & PRRED0,PLNPR0,PALPH0)  
  ELSE
    CALL GPGEO(NPROMA,KST,KEND,NFLEVG,PHI0,PHIF0,PGMV(1,1,YT0%MT),&
     & PR0,PLNPR0,PALPH0)  
  ENDIF

  ! * "rssavnabla gz" on layers and interlayers.

  CALL GPGRGEO(LNHDYN,&
   & NPROMA,KST,KEND,NFLEVG,&
   & ZRNHPPI0,PGMV(1,1,YT0%MT),PR0,PRT0L,PRT0M,&
   & PLNPR0,ZLNPR0L,ZLNPR0M,PALPH0,ZALPH0L,ZALPH0M,&
   & PQCHA0L,PQCHA0M,&
   & POROGL,POROGM,&
   & PHI0FL,PHI0FM,PGPHL,PGPHM,&
   & 'GPGRGEO')  

!*     3.1.9 COMPUTES KINETIC ENERGY.

  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      PKENE0(JROF,JLEV)=0.5_JPRB* &
       & (PGMV(JROF,JLEV,YT0%MU)**2+PGMV(JROF,JLEV,YT0%MV)**2)  
    ENDDO
  ENDDO

!*     3.1.10 COMPUTES HALF-LEVEL WINDS.

  IF (.NOT.LVERTFE) THEN

    ! * this part is not yet coded for lvertfe=true.
    !   Currently we need it:
    !   - in the hydrostatic model if LMPA=T
    !   - in the NH model.
    !   for lvertfe=true the half level winds must not be computed,
    !    only the surface winds must be computed.

    CALL GPHLWI(NPROMA,KST,KEND,PLNPR0,PALPH0,PWW0,'GPHLWI')

    CALL GPHLUV(NPROMA,KST,KEND,PWW0,PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),&
     & PLHU0,PLHV0,&
     & 'GPHLUV')  

    LLDER=LNHDYN
    CALL GPUVS( &
     ! --- INPUT --------------------------------------------------------------
     & NFLEVG,NPROMA,KST,KEND,LLDER, &
     & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV), &
     & PGMV(1,1,YT0%MDIV),PGMV(1,1,YT0%MVOR), &
     & PGMV(1,1,YT0%MUL),PGMV(1,1,YT0%MVL), &
     ! --- OUTPUT -------------------------------------------------------------
     & ZUS0,ZVS0,ZUS0_L,ZVS0_L,ZUS0_M,ZVS0_M &
     & )

  ENDIF

!*     3.1.11 COMPUTES MAX["(real wind)*(map factor)*(a/rs)"].

  IF (.NOT.LSLAG) THEN
    PVMX(1:NFLEVG)=-999999._JPRB

    IF (LVERCOR) THEN
      DO JLEV=1,NFLEVG
        DO JROF=KST,KEND
          PVMX(JLEV)=MAX(PVMX(JLEV),PKENE0(JROF,JLEV)*PGM(JROF)*PGM(JROF)&
           & *PVCASRS0F(JROF,JLEV))  
        ENDDO
      ENDDO
    ELSE
      DO JLEV=1,NFLEVG
        DO JROF=KST,KEND
          PVMX(JLEV)=MAX(PVMX(JLEV),PKENE0(JROF,JLEV)*PGM(JROF)*PGM(JROF))
        ENDDO
      ENDDO
    ENDIF

  ENDIF

!*     3.1.12 COMPUTES THE PRESSURE FORCE FOR THE RHS OF MOMENTUM EQN.

  CALL GPGRP( &
   ! --- INPUT ----------------------------------------------------------------
   & LVERCOR, &
   & NPROMA,NPROMVC,NPROMNH,KST,KEND,NFLEVG, &
   & ZRT0,PRT0L,PRT0M,PRDELP0,PRE0L,PRE0M,PRTGR0, &
   & PLNPR0,ZLNPR0L,ZLNPR0M,PALPH0,ZALPHPL0L,ZALPHPL0M, &
   & ZDELNHPRE0,ZLNNHPREF0L,ZLNNHPREF0M, &
   & ZRNHPPI0,PQCHA0L,PQCHA0M, &
   & PGPHL,PGPHM,PHI0FL,PHI0FM, &
   & PVCTS0F,ZVCTS0FL,ZVCTS0FM,PVCMUS0F,ZVCMUS0FL,ZVCMUS0FM,&
   ! --- OUTPUT ---------------------------------------------------------------
   & PSGRTL,PSGRTM,ZSGRTSL,ZSGRTSM, &
   ! --- INPUT-TEST -----------------------------------------------------------
   & 'GPGRP' &
   & )

!*     3.1.13 COMPUTES TERM "X".

  IF (.NOT.LVERTFE) THEN

    ! * calculation of X is not yet properly coded for lvertfe=T
    !   (in this case must use grad(gz) and (U,V) at full levels only).
    !   Currently we need it:
    !   - in the hydrostatic model if LMPA=T
    !   - in the NH model.
    CALL GPXX( &
     ! --- INPUT -------------------------------------------------------------
     & NFLEVG,NPROMA,KST,KEND,PGPHL,PGPHM, &
     & PLNPR0,ZNHPPI0,PGMV(1,1,YT0%MT),PR0, &
     & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PLHU0,PLHV0, &
     ! --- OUTPUT ------------------------------------------------------------
     & PNHXT0 &
     & )

  ENDIF

!*     3.1.14 COMPUTES dver AND grad(dver).

  IF (.NOT.LVERTFE) THEN

    ! * the following code is also OK for lvertfe=true, but the calculation
    !   of X (in PNHXT0) required to compute ZDVER0 in some cases is not yet
    !   available for lvertfe=true.
    !   Currently we need it:
    !   - in the hydrostatic model if LMPA=T
    !   - in the NH model.

    IF (LNHDYN) THEN

      IF (NVDVAR == 3) THEN
        ZDVER0(KST:KEND,1:NFLEVG)=PGMV(KST:KEND,1:NFLEVG,YT0%MSVD)
        IF (.NOT.LGWADV) THEN
          ZDVER0L(KST:KEND,1:NFLEVG)=PGMV(KST:KEND,1:NFLEVG,YT0%MSVDL)
          ZDVER0M(KST:KEND,1:NFLEVG)=PGMV(KST:KEND,1:NFLEVG,YT0%MSVDM)
        ENDIF
      ELSEIF (NVDVAR == 4) THEN
        ZDVER0(KST:KEND,1:NFLEVG)= &
         & PGMV(KST:KEND,1:NFLEVG,YT0%MSVD)-PNHXT0(KST:KEND,1:NFLEVG)
        IF (.NOT.LGWADV) THEN
          ZDVER0L(KST:KEND,1:NFLEVG)=PGMV(KST:KEND,1:NFLEVG,YT0%MSVDL)- &
           & PGMV(KST:KEND,1:NFLEVG,YT0%MNHXL)
          ZDVER0M(KST:KEND,1:NFLEVG)=PGMV(KST:KEND,1:NFLEVG,YT0%MSVDM)- &
           & PGMV(KST:KEND,1:NFLEVG,YT0%MNHXM)
        ENDIF
      ENDIF

    ELSE

      ! dver_hyd=-(R/Rd)*(D+X+(cv/cp)(omega/prehyd))
      DO JLEV=1,NFLEVG
        DO JROF=KST,KEND
          ZDVER0(JROF,JLEV)=-(PR0(JROF,JLEV)/RD)*(PGMV(JROF,JLEV,YT0%MDIV) &
           & +PNHXT0(JROF,JLEV)+(1.0_JPRB-PKAP0(JROF,JLEV))*PVVEL0(JROF,JLEV))
        ENDDO
      ENDDO

    ENDIF

  ENDIF

!*     3.1.15 COMPUTES term Y (NH model).

  IF (LNHDYN) THEN
    ! K.Y.: is it useful for LPC_OLD=F?
    CALL GNHY( &
     ! --- INPUT -------------------------------------------------------------
     & NFLEVG,NPROMA,KST,KEND, &
     & PNHXT0,ZDVER0,PR0, &
     ! --- OUTPUT ------------------------------------------------------------
     & PD3Y0 &
     & )
  ENDIF

!*     3.1.16 COMPUTES term [gw].

  IF (.NOT.LVERTFE) THEN

    ! * the following code is also OK for lvertfe=true, but the calculation
    !   of ZDVER0 in some cases is not yet available for lvertfe=true.
    !   Currently we need it:
    !   - in the hydrostatic model if LMPA=T
    !   - in the NH model.

    LLGWF0=LTWOTL.AND.LMPA
    CALL GPGW( &
     ! --- INPUT -------------------------------------------------------------
     & NFLEVG,NPROMA,KST,KEND,LLGWF0, &
     & POROGL,POROGM,PLNPR0,PALPH0,ZUS0,ZVS0, &
     & PGMV(1,1,YT0%MT),ZDVER0,ZRNHPPI0, &
     ! --- OUTPUT ------------------------------------------------------------
     & PGWT0,PGWFT0 &
     & )
    IF (LTWOTL.AND.LNHDYN.AND.LRDBBC) THEN
      PGWS(KST:KEND)=PGWT0(KST:KEND,NFLEVG)
    ENDIF

  ENDIF

!*     3.1.17 COMPUTES grad(gw) (NH model).

  IF (LNHDYN.AND. (.NOT.LGWADV)) THEN
    CALL GNHGRGW( &
     ! --- INPUT --------------------------------------------------------------
     & NPROMA,NFLEVG,KST,KEND, &
     & PGMV(1,1,YT0%MT),PGMV(1,1,YT0%MTL),PGMV(1,1,YT0%MTM), &
     & ZDVER0,ZDVER0L,ZDVER0M,ZRNHPPI0,PQCHA0L,PQCHA0M, &
     & PLNPR0,ZLNPR0L,ZLNPR0M,PALPH0,ZALPH0L,ZALPH0M, &
     & ZUS0,ZVS0,ZUS0_L,ZVS0_L,ZUS0_M,ZVS0_M, &
     & POROGL,POROGM,ZOROGLM,ZOROGLL,ZOROGMM, &
     ! --- OUTPUT -------------------------------------------------------------
     & ZGWFL,ZGWFM,ZGWHL,ZGWHM &
     & )
  ENDIF

!*     3.1.18 COMPUTES D3 (NH model).

  IF (LNHDYN) THEN
    CALL GNHD3( &
     ! --- INPUT -------------------------------------------------------------
     & NFLEVG,NPROMA,KST,KEND, &
     & PGMV(1,1,YT0%MDIV),PNHXT0,ZDVER0,PR0, &
     ! --- OUTPUT ------------------------------------------------------------
     & P3DIVG &
     & )
  ENDIF

!*     3.1.19 COMPUTES (RT prehyd [Delta log(prehyd)])/pre at t. (NH model).

  IF (LNHDYN.AND.(.NOT.LGWADV)) THEN
    DO JLEV=1,NFLEVG
      DO JROF=KST,KEND
        PRDPHI(JROF,JLEV)=1.0_JPRB/(PLNPR0(JROF,JLEV)*ZRTR0(JROF,JLEV))
      ENDDO
    ENDDO
  ENDIF

!*     3.1.20 COMPUTES [D V_surf/Dt] (NH model).

  IF (LNHDYN) THEN
    CALL GNH_TNDLAGADIAB_UVS( &
     ! --- INPUT -------------------------------------------------------------
     & NPROMA,KST,KEND, &
     & LRPLANE, &
     & PRCORI,PRATATX,PRATATH,ZUS0,ZVS0,ZSGRTSL,ZSGRTSM, &
     ! --- OUTPUT ------------------------------------------------------------
     & ZTNDUS,ZTNDVS &
     & )
  ENDIF

!*     3.1.21 COMPUTES [D(gw)/Dt] (NH model).

  IF (LNHDYN) THEN
    CALL GNH_TNDLAGADIAB_GW( &
     ! --- INPUT -------------------------------------------------------------
     & NFLEVG,NPROMA,KST,KEND, &
     & POROGL,POROGM,ZOROGLM,ZOROGLL,ZOROGMM, &
     & ZUS0,ZVS0,ZTNDUS,ZTNDVS, &
     & ZPDEP0,PRE0F,PRE0, &
     ! --- OUTPUT ------------------------------------------------------------
     & PTNDGW,PDBBC &
     & )

  ENDIF

!*     3.1.22 COMPUTES [D(pressure departure variable)/Dt] (NH model).

  IF (LNHDYN) THEN
    CALL GNH_TNDLAGADIAB_SPD( &
     ! --- INPUT -------------------------------------------------------------
     & NFLEVG,NPROMA,KST,KEND, &
     & PKAP0,P3DIVG,PVVEL0, &
     ! --- OUTPUT ------------------------------------------------------------
     & PTNDPD &
     & )
  ENDIF

!*     3.1.23 COMPUTES [D(vertical divergence variable)/Dt] (NH model).

  IF (LNHDYN.AND.(.NOT.LGWADV)) THEN
    CALL GNH_TNDLAGADIAB_SVD( &
     ! --- INPUT -------------------------------------------------------------
     & NFLEVG,NPROMA,KST,KEND, &
     & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PLHU0,PLHV0, &
     & PRDPHI,ZGWHL,ZGWHM,ZDVER0,PGMV(1,1,YT0%MDIV),P3DIVG,PTNDGW, &
     ! --- OUTPUT ------------------------------------------------------------
     & PTNDVD &
     & )
  ENDIF

ENDIF

!---------------------------------------------------
!      3.2   JV    TIME t9 CALCULATIONS
!---------------------------------------------------

IF(.NOT.LTWOTL .AND. NCURRENT_ITER == 0) THEN

!*     3.2.1 COMPUTE HALF-LAYER HYDROSTATIC PRESSURE.

  CALL GPPREH(NPROMA,KST,KEND,NFLEVG,VAH,VBH,PRE9)

!*     3.2.2 COMPUTE AUXILIARY ARRAYS RELATED TO THE VERTICAL
!            AND FULL-LAYER HYDROSTATIC PRESSURE.

  CALL GPXYB(NPROMA,KST,KEND,NFLEVG,VDELB,VC,&
   & PRE9,PDELP9(1,1),PRDELP9,PLNPR9,PALPH9,ZRTGR9,&
   & ZRPRE9,ZRPP9 &
   & )  
  CALL GPPREF(NPROMA,KST,KEND,NFLEVG,VAH,VBH,PALPH9,PRE9,PRE9F)

!*     3.2.3 COMPUTE "R", "cp" AND "kappa".

  CALL GPRCP(NPROMA,KST,KEND,NFLEVG,PGFL=PGFL,KGFLTYP=9,PCP=PCP9,PR=PR9)

!*     3.2.4 COMPUTE QUANTITIES NECESSARY FOR OPTION LVERCOR=.T..

  IF(LVERCOR)THEN
    IF (LSLAG.AND.LADVFW) THEN
      CALL GPVCRS(NPROMVC,KST,KEND,NFLEVG,&
       & PRE9F,PRE9,PVCRSSA9F,ZVCRSSA9H,PGMV(1,1,YT9%MVCASRS),ZVCASRS9H,&
       & 'GPVCRS')  
    ENDIF
  ELSE
    IF (LSLAG) THEN
      PVCRSSA9F(1:NPROMVC,1:NFLEVG)=1.0_JPRB
      ZVCRSSA9H(1:NPROMVC,0:NFLEVG)=1.0_JPRB
      ZVCASRS9H(1:NPROMVC,0:NFLEVG)=1.0_JPRB
    ENDIF
  ENDIF

!*     3.2.5 COMPUTE QUANTITIES FOR NH MODEL.

  IF (LNHDYN) THEN

    CALL GNHPRE( &
     ! --- INPUT -------------------------------------------
     & NPROMA,NFLEVG,KST,KEND,PGMV(1,1,YT9%MSPD),PRE9F, &
     ! --- OUTPUT ------------------------------------------
     & PNHPRE9F,ZNHPPI9,ZRNHPPI9,ZPDEP9 &
     & )

    DO JLEV=1,NFLEVG
      ZRRED9(KST:KEND,JLEV)=PR9(KST:KEND,JLEV)/ZNHPPI9(KST:KEND,JLEV)
    ENDDO

    CALL GNHPREH( &
     ! --- INPUT -------------------------------------------
     & NPROMA,NFLEVG,KST,KEND,PGMV(1,1,YT9%MSPD),PRE9, &
     ! --- OUTPUT ------------------------------------------
     & PNHPRE9H,ZDELNHPRE9 &
     & )

  ELSE

    ZRNHPPI9(1:NPROMA,1:NFLEVG)=1.0_JPRB

  ENDIF

!*     3.2.8 COMPUTES THE GEOPOTENTIAL HEIGHT "gz" AND ITS GRADIENT.

! * "gz" on layers and interlayers.

  IF((LDLDIAB.OR.LSIMPH)) THEN
    PHI9(KST:KEND,NFLEVG)=POROG(KST:KEND)
    IF(LNHDYN) THEN
      CALL GPGEO(NPROMA,KST,KEND,NFLEVG,PHI9,PHIF9,&
       & PGMV(1,1,YT9%MT),ZRRED9,PLNPR9,PALPH9)  
    ELSE
      CALL GPGEO(NPROMA,KST,KEND,NFLEVG,PHI9,PHIF9,&
       & PGMV(1,1,YT9%MT),PR9,PLNPR9,PALPH9)  
    ENDIF
  ENDIF

!*     3.2.10 COMPUTES HALF-LEVEL WINDS.

  IF (.NOT.LVERTFE) THEN

    ! * same remark as for time t half-level winds (not yet properly coded
    !   for lvertfe=true.

    CALL GPHLUV(NPROMA,KST,KEND,PWW0,PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),&
     & ZLHU9,ZLHV9,&
     & 'GPHLUV')  

    LLDER=.FALSE.
    CALL GPUVS( &
     ! --- INPUT --------------------------------------------------------------
     & NFLEVG,NPROMA,KST,KEND,LLDER, &
     & PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV), &
     & PGMV(1,1,YT9%MDIV),PGMV(1,1,YT9%MVOR), &
     & PGMV(1,1,YT9%MUL),PGMV(1,1,YT9%MVL), &
     ! --- OUTPUT -------------------------------------------------------------
     & ZUS9,ZVS9,ZDUM,ZDUM,ZDUM,ZDUM &
     & )

  ENDIF

!*     3.2.13 COMPUTES TERM "X".

  IF (.NOT.LVERTFE) THEN

    ! * calculation of X is not yet properly coded for lvertfe=T
    !   (in this case must use grad(gz) and (U,V) at full levels only).
    !   Currently we need it:
    !   - in the hydrostatic model if LMPA=T
    !   - in the NH model.

    ! caution: must use "R" and "pre/prehyd" at time t.
    CALL GPXX( &
     ! --- INPUT -------------------------------------------------------------
     & NFLEVG,NPROMA,KST,KEND,PGPHL,PGPHM, &
     & PLNPR9,ZNHPPI0,PGMV(1,1,YT9%MT),PR0, &
     & PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),ZLHU9,ZLHV9, &
     ! --- OUTPUT ------------------------------------------------------------
     & PNHXT9 &
     & )

  ENDIF

!*     3.2.14 COMPUTES dver.

  IF (.NOT.LVERTFE) THEN

    ! * the following code is also OK for lvertfe=true, but the calculation
    !   of X (in PNHXT9) required to compute ZDVER9 in some cases is not yet
    !   available for lvertfe=true.
    !   Currently we need it:
    !   - in the hydrostatic model if LMPA=T
    !   - in the NH model.

    IF (LNHDYN) THEN

      IF (NVDVAR == 3) THEN
        ZDVER9(KST:KEND,1:NFLEVG)=PGMV(KST:KEND,1:NFLEVG,YT9%MSVD)
      ELSEIF (NVDVAR == 4) THEN
        ZDVER9(KST:KEND,1:NFLEVG)= &
         & PGMV(KST:KEND,1:NFLEVG,YT9%MSVD)-PNHXT9(KST:KEND,1:NFLEVG)
      ENDIF

    ELSE

      ! dver_hyd=-(R/Rd)*(D+X+(cv/cp)(omega/prehyd))
      !  Caution: must use R, Kappa and (omega/prehyd) at time t.
      DO JLEV=1,NFLEVG
        DO JROF=KST,KEND
          ZDVER9(JROF,JLEV)=-(PR0(JROF,JLEV)/RD)*(PGMV(JROF,JLEV,YT9%MDIV) &
           & +PNHXT9(JROF,JLEV)+(1.0_JPRB-PKAP0(JROF,JLEV))*PVVEL0(JROF,JLEV))
        ENDDO
      ENDDO

    ENDIF

  ENDIF

!*     3.2.15 COMPUTES term Y (NH model).

  IF (LNHDYN) THEN
    ! caution: must use "R" at time t.
    ! K.Y.: is it useful for LPC_OLD=F?
    CALL GNHY( &
     ! --- INPUT -------------------------------------------------------------
     & NFLEVG,NPROMA,KST,KEND, &
     & PNHXT9,ZDVER9,PR0, &
     ! --- OUTPUT ------------------------------------------------------------
     & PD3Y9 &
     & )
  ENDIF

!*     3.2.16 COMPUTES term [gw].

  IF (.NOT.LVERTFE) THEN

    ! * the following code is also OK for lvertfe=true, but the calculation
    !   of ZDVER0 in some cases is not yet available for lvertfe=true.
    !   Currently we need it:
    !   - in the hydrostatic model if LMPA=T
    !   - in the NH model.

    LLGWF9=(.NOT.LTWOTL).AND.LMPA
    CALL GPGW( &
     ! --- INPUT -------------------------------------------------------------
     & NFLEVG,NPROMA,KST,KEND,LLGWF9, &
     & POROGL,POROGM,PLNPR9,PALPH9,ZUS9,ZVS9, &
     & PGMV(1,1,YT9%MT),ZDVER9,ZRNHPPI9, &
     ! --- OUTPUT ------------------------------------------------------------
     & PGWT9,PGWFT9 &
     & )
    IF (LNHDYN.AND.LRDBBC) THEN
      PGWS(KST:KEND)=PGWT9(KST:KEND,NFLEVG)
    ENDIF

  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       4.    INITIALISE AUXILIARY VARIABLES.
!              -------------------------------

IF (NCURRENT_ITER > 0 .AND. LPC_OLD) THEN

  CALL GPHLUV(NPROMA,KST,KEND, &
   & PGPNH(1,MGPNH_WW),PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),&
   & PLHU0,PLHV0,&
   & 'GPHLUV')  

ENDIF

!     ------------------------------------------------------------------

!*       5.    TIME DIMENSION.
!              ---------------

IF ((NCURRENT_ITER == 0).OR.(NCURRENT_ITER > 0 .AND. LPC_FULL)) THEN
  CALL GPINISLB(&
   ! --- INPUT ---------------------------------------------------------
   & KST,KEND,PTE, &
   & PGFL, &
   & PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),PGMV(1,1,YT9%MT), &
   & PGMV(1,1,YT9%MSPD),PGMV(1,1,YT9%MSVD),PNHXT9, &
   & PGMVS(1,YT9%MSP), &
   & PVVEL0,PRE0F, &
   ! --- OUTPUT --------------------------------------------------------
   & PGMVT1(1,1,YT1%MU),PGMVT1(1,1,YT1%MV),PGMVT1(1,1,YT1%MT),PGFLT1, &
   & PGMVT1(1,1,YT1%MSPD),PGMVT1(1,1,YT1%MSVD),PGMVT1(1,1,YT1%MNHX), &
   & PGMVT1S(1,YT1%MSP), &
   & PB2(1,MSLB2VVEL),PQICE,PQLI, &
   ! --- INPUT-TEST ----------------------------------------------------
   & 'GPINISLB')  

  IF (LSLAG.AND.LVERCOR) THEN
    CALL GPINISLB2VC(KST,KEND,PB2(1,MSLB2VCVWEI))
  ENDIF

ENDIF

IF (NCURRENT_ITER == 0) THEN

  IF ((LDLDIAB.OR.LSIMPH).AND.(.NOT.LDLADNMI)) THEN
    DO JFLD=1,NGPP
      IFLD9 = MGP9+JFLD-1
      IFLD0 = MGP0+JFLD-1
      IF (LTWOTL) THEN
        PGP1(KST:KEND,JFLD)=PGP(KST:KEND,IFLD0)*PTE
      ELSE
        PGP1(KST:KEND,JFLD)=PGP(KST:KEND,IFLD9)*PTE
      ENDIF
    ENDDO
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       6.    STORE T9 ARRAYS FOR NH TRAJECTORY.
!              ----------------------------------

IF (LNHDYN.AND.LTRAJNH.AND. &
 & ((NCURRENT_ITER == 0).OR.(NCURRENT_ITER > 0 .AND. LPC_FULL))) THEN
  INHFIELDS=NG3NH95*NFLEVG+1
  CALL WRNHTRAJM(NSTEP,KST,KEND,KSTGLO,KPCT,INHFIELDS,&
   & PGMV(1,1,YT0%MSPD),PGMV(1,1,YT9%MSVD),PGMV(1,1,YT9%MVOR),&
   & PGMV(1,1,YT9%MDIV),PGMV(1,1,YT9%MUL),PGMV(1,1,YT9%MVL),&
   & PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),PGMV(1,1,YT9%MT),&
   & PGMVS(1,YT9%MSP))  
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPG_GP',1,ZHOOK_HANDLE)
END SUBROUTINE CPG_GP
