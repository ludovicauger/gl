SUBROUTINE CPG_GP( &
!---------------------------------------------------------------------
! - INPUT .
 & CDCONF, &
 & KST,KEND,KSTC,KENDC,KPCT,KSTGLO, &
 & KGPN3Y,KGPNRR,KGPNGL,KGPNGM,KGPNWW, &
 & LDLNHSITER,LDFULLIMP,LDLFSTEP,LDLDIAB,LDLSLPHY,LDLADNMI, &
 & PLS,PLSAMV,PTE, &
 & PGM,PGNORDL,PGNORDM,PRCORIC,PGNORDLCL,PGNORDMCL,PGNORDMCM, &
 & PRATATX,PRATATH,POROG, &
 & POROGL_RE,POROGM_RE,POROGLL_RE,POROGMM_RE,POROGLM_RE, &
 & PEVT0, &
 & PTT0,PQT0,PO3T0,PLT0,PIT0,PAT0,PSVT0,PSPDT0,PSVDT0,PSVDAUXT0,PSPT0, &
 & PSPT0L,PSPT0M, &
!---------------------------------------------------------------------
! - INPUT/OUTPUT .
 & PVMX, &
 & PUT0,PVT0, &
 & PDIVT0,PVORT0,PUT0L,PVT0L,PTT0L,PTT0M,PQT0L,PQT0M,PO3T0L,PO3T0M, &
 & PLT0L,PLT0M,PIT0L,PIT0M,PSVT0L,PSVT0M, &
 & PSPDT0L,PSPDT0M,PSVDT0L,PSVDT0M,PSVDAUXT0L,PSVDAUXT0M, &
!---------------------------------------------------------------------
! - OUTPUT .
 & POROGL,POROGM,POROGLL,POROGMM,POROGLM, &
 & PZSPT0,PZSPT0L,PZSPT0M, &
 & PRE0,PRE0L,PRE0M,PRE0F,PDELP0,PRDELP0,PLNPR0,PALPH0, &
 & PLHU0,PLHV0, &
 & PHI0,PHIF0,PHI0FL,PHI0FM,PCP0,PR0,PRTGR0, &
 & PKAP0,PRRED0,PRTR0,PEVEL0,PVVEL0,PSDVBC0,PKENE0, &
 & PSGRTL,PSGRTM,PGPHL,PGPHM,PGRAWL,PGRAWM, &
 & PSDIV0,PDIVP0,PSDFI0,PRT0L,PRT0M,PWW0, &
 & PVCRSSA0F,PVCRSSA0FL,PVCRSSA0FM,PVCRSSA0H, &
 & PVCASRS0F,PVCASRS0H,PVCTS0F,PVCMUS0F,PVCW0F, &
 & PUT9,PVT9,PTT9,PQT9,PO3T9,PLT9,PIT9,PAT9,PSVT9, &
 & PSPDT9,PSVDT9,PSVDAUXT9,PSPT9,PZSPT9, &
 & PDIVT9,PVORT9,PUT9L,PVT9L,PTT9L,PTT9M,PSPT9L,PSPT9M,PZSPT9L,PZSPT9M, &
 & PSPDT9L,PSPDT9M,PSVDT9L,PSVDT9M, &
 & PRE9,PRE9F,PDELP9,PRDELP9,PLNPR9,PALPH9, &
 & PLHU9,PLHV9, &
 & PHI9,PHIF9,PCP9,PR9, &
 & PVCRSSA9F,PVCASRS9F, &
 & PEDOTT9,PUNLT9,PVNLT9,PTNLT9,PSPNLT9,PSPDNLT9,PVWVNLT9,PYNLT9,PNHXT9, &
 !---- iterative schemes arrays ( jv, 03/2002) ---
 & PCUNLT9,PCVNLT9,PCTNLT9,PCSPNLT9,PCSPDNLT9,PCVWVNLT9,PCSVDAUXT9, &
 !------------------------------------------------
 & PGP,PSTOBUF,PGPNH,PGP1,PB2,PB2AUX, &
 & PKOZO,PQS,PQICE,PQLI, &
!---------------------------------------------------------------------
! - INPUT-TEST .
 & CDLOCK)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NFPASS   ,NPROMA   ,NPROMM   ,NPROMNH  ,&
            &NPROMVC  ,NFGPNH  ,NSLEVW
USE YOMCT0   , ONLY : LSLAG    ,LTWOTL   ,LSPRT    ,LNHDYN   ,LVERCOR  ,&
            &LRUBC ,LPC_NOTR , LPC_OLD, LPC_FULL ,LPC_XIDT, LTENC
USE YOMCT3   , ONLY : NSTEP
USE YOMCST   , ONLY : RD       ,RV
USE YOMDYN   , ONLY : SITLAH   ,SITLAF   ,SIDPHI   ,LADVFW   ,NCURRENT_ITER
USE YOMDYNA  , ONLY : NPDVAR
USE YOMGEM   , ONLY : VBH      ,VAH      ,VC       ,VDELB    ,NSTTYP   ,&
            &RSTRET
USE YOMSC2   , ONLY : NFLDSLB1 ,NFLDSLB2
USE YOMGPPB  , ONLY : GPPBUF
USE YEMGNHB  , ONLY : GPNHBUF
USE YOMNUD   , ONLY : NFNUDG   ,LNUDG
USE YOMSNU   , ONLY : XPNUDG
USE YOMIOPNH , ONLY : LTRAJNH  ,NG3NH95
USE YOMMASS  , ONLY : LMASCOR
USE YOMSIMPHL, ONLY : LSIMPH
USE YOEPHY   , ONLY : LEO3CH
USE YOPHLC   , ONLY : LSPHLC
USE YOMDPHY  , ONLY : NGP      ,NGPP     ,NCSS     ,NVCLIS   ,NTOZ1D   ,&
            &NTOZ2D   ,NTOZ3D
USE YOMCVER  , ONLY : LVERTFE
USE YOMPONG  , ONLY : NSPONGE
USE PTRGP0   , ONLY : MGP0     ,MTSLNU0  ,MQLINU0  ,MFSNNU0  ,MTRENU0  ,&
            &MWRENU0
USE PTRGP9   , ONLY : MGP9
USE PTRGPD   , ONLY : MVFZ0F   ,MVFALBF  ,MVFEMISF ,MVFITM   ,MVVIVEG  ,&
            &MVVD2    ,MVVZ0H   ,MVUST
USE PTRSLB1  , ONLY : MSLBUF1
USE PTRSLB2  , ONLY : MSLB2U1  ,MSLB2V1  ,MSLB2T1  ,MSLB2Q1  ,MSLB2O31 ,&
            &MSLB2L1  ,MSLB2I1  ,MSLB2A1  ,MSLB2PD1 ,MSLB2VD1 ,MSLB2SV1 ,&
            &MSLB2SP1 ,MSLB2U0  ,MSLB2V0  ,MSLB2T0  ,MSLB2SP0 ,MSLB2VVEL,&
            &MSLB2VCVWEI,&
            &MSLB2PCU1 ,MSLB2PCV1 ,MSLB2PCT1 ,&
            &MSLB2PCPD1,MSLB2PCVD1,MSLB2PCSP1
USE YOMAUX   , ONLY : NFLDSLB2AUX, MSLB2VDAUX1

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
!        CDCONF    : configuration.
!        KST       : first element of work.
!        KEND      : last element of work.
!        KSTC,KENDC: the same as KST,KEND but including zone C for ALADIN.
!        KPCT      : packet number.
!        KSTGLO    : global offset.
!        KGPN3Y    : pointer in PGPNH for stranger "Y".
!        KGPNRR    : pointer in PGPNH for "reduced" gas constant leval 0.
!        KGPNGL    : pointer in PGPNH for
!        KGPNGM    : pointer in PGPNH for
!        KGPNWW    : pointer in PGPNH for weights to compute (U,V) on interlay.
!        LDLNHSITER: .T.: NH iteration after Bubnova et al. (1995).
!        LDFULLIMP : .T.: predictor-corrector timestepping activated.
!        LDLFSTEP  : .T.: first time-step?
!        LDLDIAB   : .T. if complete physics is activated.
!        LDLSLPHY  : .T.: split physics activated.
!        LDLADNMI  : .T. if adiabatic NNMI iteration.
!        PLS       : 0. if SL scheme, 1. if EUL scheme.
!        PLSAMV    : 1. or 0. according to "lslag" and "ladvamv".
!        PTE       : 1. or 0. according to different configurations.
!        PGM       : mapping factor.
!        PGNORDL   : zonal component ("Gnordl") of the unit vector
!                    directed towards the true North pole.
!        PGNORDM   : meridian component ("Gnordm") of the unit vector
!                    directed towards the true North pole.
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
!        PEVT0     : "etadot (d prehyd / d eta)" at the top.
!        PTT0      : temperature "T" at time t.
!        PQT0      : humidity "q" at t.
!        PO3T0     : ozon mixing ratio "O3" at t.
!        PLT0      : liquid water "ql" at t.
!        PIT0      : ice "qi" at t.
!        PAT0      : cloud fraction "qa" at t.
!        PSVT0     : passive scalars at t.
!        PSPDT0    : NH variable "P" at time t.
!        PSVDT0    : NH variable "d" at time t.
!        PSVDAUXT0 : auxiliary NH variable "d3" at time t (if NVDVAR=4).
!        PSPT0     : "ln(prehyds)" at t.
!        PSPT0L    : zonal component of "vnabla' ln(prehyds)" at t.
!        PSPT0M    : meridian component of "vnabla' ln(prehyds)" at t.

!     INPUT/OUTPUT:
!     -------------
!        PVMX      : max of | |horizontal wind|/rs |.
!        --- remark for the following variables P[X]T0:
!            as input contains reduced variables (U',V',D',zeta');
!            as output contains geographical var. (MU',MV',M**2 D',M**2 zeta')
!        PUT0      : zonal wind time t on layers.
!        PVT0      : meridian wind time t on layers.
!        PDIVT0    : divergence at t.
!        PVORT0    : vorticity at t.
!        --- remark for the following variables P[X]T0L:
!            as input contains reduced variables (vnablax' U,vnablax' V);
!            as output contains (M**2 vnablax' U,M**2 vnablax' V);
!            the following comments are valid as output.
!        PUT0L     : zonal component of "rssavnabla U-wind" at t.
!        PVT0L     : zonal component of "rssavnabla V-wind" at t.
!        --- remark for the following variables P[X]T0L and P[X]T0M:
!            as input contains reduced variables "vnabla' X";
!            as output contains "M vnabla' X = rssavnabla X";
!            the following comments are valid as output.
!        PTT0L     : zonal component of "rssavnabla T" at t.
!        PTT0M     : meridian component of "rssavnabla T" at t.
!        PQT0L     : zonal component of "rssavnabla q" at t.
!        PQT0M     : meridian component of "rssavnabla q" at t.
!        PO3T0L    : zonal component of "rssavnabla O3" at t.
!        PO3T0M    : meridian component of "rssavnabla O3" at t.
!        PLT0L     : zonal component of "rssavnabla ql" at t.
!        PLT0M     : meridian component of "rssavnabla ql" at t.
!        PIT0L     : zonal component of "rssavnabla qi" at t.
!        PIT0M     : meridian component of "rssavnabla qi" at t.
!        PSVT0L    : zonal component of "rssavnabla 'pass scal'" at t.
!        PSVT0M    : meridian component of "rssavnabla 'pass scal'" at t.
!        PSPDT0L   : zonal component of "rssavnabla P" at t (NH).
!        PSPDT0M   : meridian component of "rssavnabla P" at t (NH).
!        PSVDT0L   : zonal component of "rssavnabla d" at t (NH).
!        PSVDT0M   : meridian component of "rssavnabla d" at t (NH).
!        PSVDAUXT0L: zonal comp. of "rssavnabla d3" at t (NH).
!        PSVDAUXT0M: meridian comp. of "rssavnabla d3" at t (NH).

!     OUTPUT:
!     -------
!        POROGL    : zonal component of "rssavnabla(surf orography)"
!        POROGM    : meridian component of "rssavnabla(surf orography)"
!        POROGLL   : second order zonal semi-reduced der. of the orography.
!        POROGMM   : second order merid semi-reduced der. of the orography.
!        POROGLM   : second order crossed semi-reduced der. of the orography.
!        PZSPT0    : the same as PSPT0.
!        PZSPT0L   : zonal component of "rssavnabla ln(prehyds)" at t.
!        PZSPT0M   : meridian component of "rssavnabla ln(prehyds)" at t.
!        PRE0      : hydrostatic pressure "prehyd" on interlayers at time t.
!        PRE0L     : zonal component of "rssavnabla prehyds" at t.
!        PRE0M     : meridian component of "rssavnabla prehyds" at t.
!        PRE0F     : hydrostatic pressure "prehyd" on layers at time t.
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
!        PSDIV0    : vertical integral of divergence without
!                   "lrubc" and "delta m=1" contributions.
!        PSDFI0    : vertical integral of divergence with
!                    "lrubc" and with "delta m=1" contributions
!                    for "etadot d prehyd / d eta", and with the
!                    physics of "delta m=1".
!        PDIVP0    : "rssavnabla( (rs/a) * vec(V) * (Delta prehyd) )" on layers.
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
!        PUT9      : zonal wind time t-dt on layers.
!        PVT9      : meridian wind time t-dt on layers.
!        PTT9      : temperature at t-dt.
!        PQT9      : humidity at t-dt.
!        PO3T9     : ozon mixing ratio at t-dt.
!        PLT9      : liquid water at t-dt.
!        PIT9      : ice at t-dt.
!        PAT9      : cloud fraction at t-dt.
!        PSVT9     : passive scalars at t-dt.
!        PSPDT9    : NH variable "P" at t-dt.
!        PSVDT9    : NH variable "d" at t-dt.
!        PSVDAUXT9 : auxiliary NH variable "d3" at t-dt.
!        PSPT9     : "ln(prehyds)" at t-dt.
!        PZSPT9    : the same as PSPT9.
!        PDIVT9    : divergence at t-dt.
!        PVORT9    : vorticity at t-dt.
!        PUT9L     : zonal component of "rssavnabla U" at t-dt.
!        PVT9L     : zonal component of "rssavnabla V" at t-dt.
!        PTT9L     : zonal component of "rssavnabla T" at t-dt.
!        PTT9M     : meridian component of "rssavnabla T" at t-dt.
!        PSPT9L    : zonal component of "vnabla' ln(prehyds)" at t-dt.
!        PSPT9M    : meridian component of "vnabla' ln(prehyds)" at t-dt.
!        PZSPT9L   : zonal component of "rssavnabla ln(prehyds)" at t-dt.
!        PZSPT9M   : meridian component of "rssavnabla ln(prehyds)" at t-dt.
!        PSPDT9L   : zonal component of "rssavnabla P" at t-dt (NH).
!        PSPDT9M   : meridian component of "rssavnabla P" at t-dt (NH).
!        PSVDT9L   : zonal component of "rssavnabla d" at t-dt (NH).
!        PSVDT9M   : meridian component of "rssavnabla d" at t-dt (NH).
!        PRE9      : hydrostatic pressure "prehyd" on interlayers at t-dt.
!        PRE9F     : hydrostatic pressure "prehyd" on layers at time t-dt.
!        PDELP9    : hydrostatic pressure depth of layers at t-dt.
!        PRDELP9   : 1/(hydrostatic pressure depth of layers) at t-dt.
!        PLNPR9    : "delta" on layers at time t-dt.
!        PALPH9    : "alpha" on layers at time t-dt.
!        PLHU9     : zonal wind time t-dt on interlayers.
!        PLHV9     : meridian wind time t-dt on interlayers.
!        PHI9      : geopotential height "gz" at t-dt on interlayers.
!        PHIF9     : geopotential height "gz" at t-dt on layers.
!        PCP9      : "cp" at t-dt.
!        PR9       : air constant "R" at t-dt.
!        PVCRSSA9F : "rs/a" on layers at t-dt.
!        PVCASRS9F : "a/rs" on layers at t-dt.
!        PEDOTT9   : "etadot" at t-dt.
!        PUNLT9    : nonlinear term in U-equn at t-dt. (predictor)
!        PVNLT9    : nonlinear term in V-equn at t-dt. (predictor)
!        PTNLT9    : nonlinear term in T-equn at t-dt. (predictor)
!        PSPNLT9   : nonlinear term in ps-equn at t-dt. (predictor)
!        PSPDNLT9  : nonlinear term in "P"-equn at t-dt. (predictor)
!        PVWVNLT9  : nonlinear term in "vwv"-equn at t-dt. (predictor)

!        PCUNLT9   : nonlinear term in U-equn at t. (corrector)
!        PCVNLT9   : nonlinear term in V-equn at t. (corrector)
!        PCTNLT9   : nonlinear term in T-equn at t. (corrector)
!        PCSPDNLT9 : nonlinear term in "P"-equn at t. (corrector)
!        PCVWVNLT9 : nonlinear term in "vwv"-equn at t. (corrector)
!        PCSVDAUXT9: term d3+X-d4 at t used if d4 in NH. (corrector)
!        PCSPNLT9  : nonlinear term in continuity-equn at t (corrector)

!        PYNLT9    : nonlinear term in Y-corr. s.-i. at t-dt.
!        PNHXT9    : term X at time t-dt for extrapolations if d4 in NH.
!        PGP       : surface fields.
!        PSTOBUF   : auxiliary buffer to store surface hydrostatic pressure.
!        PGPNH     : buffer containing some fields used only in the NH model.
!        PGP1      : surface fields at t+dt.
!        PB2       : "SLB2" buffer.
!        PB2AUX    : auxiliary "SLB2" buffer.
!        PKOZO     : fields for photochemistery of ozon.
!        PQS       : specific humidity at surface level.
!        PQICE     : specific humidity of solid water for radiation.
!        PQLI      : specific humidity of liquid water for radiation.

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

!     Modifications.
!     --------------
!      Original : 01-08-16
!      01-11-15 : C. Fischer - NPDVAR becomes IPDVAR before merge to CY24R4
!      01-12-11 : C. Fischer - NPDVAR reappears
!      04 JAN 2002: K.YESSAD - pruning; thin layer hyp relaxation for SL.
!      03-2002      J.Vivoda : - nonlinear model calculation organized according time
!                              - PC schemes for NH dynamics (LPC_XXXX keys)
!      02-04-22 : C. Fischer - add call to wrnhtrajm (moved from mf_phys)
!      02-09-18 : C. Moussy  - add call gptenc (1.1) 
!      02-07-09 : C. Fischer - add cdlock values to calls (gphluv,gphlwi,gnhgrp)
!      02-09-30 : P. Smolikova - variable d4 in NH
!      12-10-2002, J. Masek  - phasing of PC bugfix
!                            - introducing new sponge (modified interface
!                              to GPSPNG, LEPONGE replaced by NSPONGE)
!      Modified 08-2002 C. Smith : use "w" as prognostic variable in the
!       semi-lag advection of vertical divergence in the NH model.
!      03-01-31 : P. Smolikova - variable d4 in 2tl PC NH
!      03-05-01 : P. Termonia - change argument in call gptenc KEND -> KENDC

!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

!     ------------------------------------------------------------------

! * INPUT:
CHARACTER*1,INTENT(IN):: CDCONF
INTEGER_M,INTENT(IN)  :: KST
INTEGER_M,INTENT(IN)  :: KEND
INTEGER_M,INTENT(IN)  :: KSTC
INTEGER_M,INTENT(IN)  :: KENDC
INTEGER_M,INTENT(IN)  :: KPCT
INTEGER_M,INTENT(IN)  :: KSTGLO
INTEGER_M,INTENT(IN)  :: KGPN3Y
INTEGER_M,INTENT(IN)  :: KGPNRR
INTEGER_M,INTENT(IN)  :: KGPNGL
INTEGER_M,INTENT(IN)  :: KGPNGM
INTEGER_M,INTENT(IN)  :: KGPNWW
LOGICAL,INTENT(IN)    :: LDLNHSITER
LOGICAL,INTENT(IN)    :: LDFULLIMP
LOGICAL,INTENT(IN)    :: LDLFSTEP
LOGICAL,INTENT(IN)    :: LDLDIAB
LOGICAL,INTENT(IN)    :: LDLSLPHY
LOGICAL,INTENT(IN)    :: LDLADNMI
REAL_B,INTENT(IN)     :: PLS
REAL_B,INTENT(IN)     :: PLSAMV
REAL_B,INTENT(IN)     :: PTE
! * geographical quantities.
REAL_B,INTENT(IN)     :: PGM(NPROMA)
REAL_B,INTENT(IN)     :: PGNORDL(NPROMA)
REAL_B,INTENT(IN)     :: PGNORDM(NPROMA)
REAL_B,INTENT(IN)     :: PRCORIC(NPROMA)
REAL_B,INTENT(IN)     :: PGNORDLCL(NPROMA)
REAL_B,INTENT(IN)     :: PGNORDMCL(NPROMA)
REAL_B,INTENT(IN)     :: PGNORDMCM(NPROMA)
REAL_B,INTENT(IN)     :: PRATATX(NPROMA)
REAL_B,INTENT(IN)     :: PRATATH(NPROMA)
REAL_B,INTENT(IN)     :: POROG(NPROMA)
REAL_B,INTENT(IN)     :: POROGL_RE(NPROMA)
REAL_B,INTENT(IN)     :: POROGM_RE(NPROMA)
REAL_B,INTENT(IN)     :: POROGLL_RE(NPROMNH)
REAL_B,INTENT(IN)     :: POROGMM_RE(NPROMNH)
REAL_B,INTENT(IN)     :: POROGLM_RE(NPROMNH)
REAL_B,INTENT(IN)     :: PEVT0(NPROMA)
! * t quantities.
REAL_B,INTENT(IN)     :: PTT0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PQT0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PO3T0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PLT0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PIT0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PAT0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PSVT0(NPROMA,NFLEVG,NFPASS)
REAL_B,INTENT(IN)     :: PSPDT0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PSVDT0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PSVDAUXT0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PSPT0(NPROMA)
REAL_B,INTENT(IN)     :: PSPT0L(NPROMA)
REAL_B,INTENT(IN)     :: PSPT0M(NPROMA)

! * INPUT/OUTPUT:
! * geographical quantities.
REAL_B,INTENT(INOUT)  :: PVMX(NFLEVG)
! * t quantities.
REAL_B,INTENT(INOUT)  :: PUT0(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PVT0(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PDIVT0(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PVORT0(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PUT0L(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PVT0L(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PTT0L(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PTT0M(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PQT0L(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PQT0M(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PO3T0L(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PO3T0M(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PLT0L(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PLT0M(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PIT0L(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PIT0M(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PSVT0L(NPROMA,NFLEVG,NFPASS)
REAL_B,INTENT(INOUT)  :: PSVT0M(NPROMA,NFLEVG,NFPASS)
REAL_B,INTENT(INOUT)  :: PSPDT0L(NPROMNH,NFLEVG)
REAL_B,INTENT(INOUT)  :: PSPDT0M(NPROMNH,NFLEVG)
REAL_B,INTENT(INOUT)  :: PSVDT0L(NPROMNH,NFLEVG)
REAL_B,INTENT(INOUT)  :: PSVDT0M(NPROMNH,NFLEVG)
REAL_B,INTENT(INOUT)  :: PSVDAUXT0L(NPROMNH,NFLEVG)
REAL_B,INTENT(INOUT)  :: PSVDAUXT0M(NPROMNH,NFLEVG)

! * OUTPUT:
REAL_B,INTENT(OUT)    :: POROGL(NPROMA)
REAL_B,INTENT(OUT)    :: POROGM(NPROMA)
REAL_B,INTENT(OUT)    :: POROGLL(NPROMNH)
REAL_B,INTENT(OUT)    :: POROGMM(NPROMNH)
REAL_B,INTENT(OUT)    :: POROGLM(NPROMNH)
REAL_B,INTENT(OUT)    :: PZSPT0(NPROMA)
REAL_B,INTENT(OUT)    :: PZSPT0L(NPROMA)
REAL_B,INTENT(OUT)    :: PZSPT0M(NPROMA)
REAL_B,INTENT(OUT)    :: PRE0(NPROMA,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PRE0L(NPROMA)
REAL_B,INTENT(OUT)    :: PRE0M(NPROMA)
REAL_B,INTENT(OUT)    :: PRE0F(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PDELP0(NPROMA,0:NFLEVG+1)
REAL_B,INTENT(OUT)    :: PRDELP0(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PLNPR0(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PALPH0(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PLHU0(NPROMNH,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PLHV0(NPROMNH,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PHI0(NPROMA,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PHIF0(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PHI0FL(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PHI0FM(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PCP0(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PR0(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PRTGR0(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PKAP0(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PRRED0(NPROMNH,NFLEVG)
REAL_B,INTENT(OUT)    :: PRTR0(NPROMNH,NFLEVG)
REAL_B,INTENT(OUT)    :: PEVEL0(NPROMA,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PVVEL0(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PSDVBC0(NPROMA,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PKENE0(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PSGRTL(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PSGRTM(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PGPHL(NPROMNH,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PGPHM(NPROMNH,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PGRAWL(NPROMNH,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PGRAWM(NPROMNH,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PSDIV0(NPROMA,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PDIVP0(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PSDFI0(NPROMA,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PRT0L(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PRT0M(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PWW0(NPROMNH,NFLEVG)
REAL_B,INTENT(OUT)    :: PVCRSSA0F(NPROMVC,NFLEVG)
REAL_B,INTENT(OUT)    :: PVCRSSA0FL(NPROMVC,NFLEVG)
REAL_B,INTENT(OUT)    :: PVCRSSA0FM(NPROMVC,NFLEVG)
REAL_B,INTENT(OUT)    :: PVCRSSA0H(NPROMVC,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PVCASRS0F(NPROMVC,NFLEVG)
REAL_B,INTENT(OUT)    :: PVCASRS0H(NPROMVC,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PVCTS0F(NPROMVC,NFLEVG)
REAL_B,INTENT(OUT)    :: PVCMUS0F(NPROMVC,NFLEVG)
REAL_B,INTENT(OUT)    :: PVCW0F(NPROMVC,NFLEVG)
! * t-dt quantities.
REAL_B,INTENT(OUT)    :: PUT9(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PVT9(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PTT9(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PQT9(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PO3T9(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PLT9(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PIT9(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PAT9(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PSVT9(NPROMA,NFLEVG,NFPASS)
REAL_B,INTENT(OUT)    :: PSPDT9(NPROMNH,NFLEVG)
REAL_B,INTENT(OUT)    :: PSVDT9(NPROMNH,NFLEVG)
REAL_B,INTENT(OUT)    :: PSVDAUXT9(NPROMNH,NFLEVG)
REAL_B,INTENT(OUT)    :: PSPT9(NPROMA)
REAL_B,INTENT(OUT)    :: PZSPT9(NPROMA)
REAL_B,INTENT(OUT)    :: PDIVT9(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PVORT9(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PUT9L(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PVT9L(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PTT9L(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PTT9M(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PSPT9L(NPROMA)
REAL_B,INTENT(OUT)    :: PSPT9M(NPROMA)
REAL_B,INTENT(OUT)    :: PZSPT9L(NPROMA)
REAL_B,INTENT(OUT)    :: PZSPT9M(NPROMA)
REAL_B,INTENT(OUT)    :: PSPDT9L(NPROMNH,NFLEVG)
REAL_B,INTENT(OUT)    :: PSPDT9M(NPROMNH,NFLEVG)
REAL_B,INTENT(OUT)    :: PSVDT9L(NPROMNH,NFLEVG)
REAL_B,INTENT(OUT)    :: PSVDT9M(NPROMNH,NFLEVG)
REAL_B,INTENT(OUT)    :: PRE9(NPROMA,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PRE9F(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PDELP9(NPROMA,0:NFLEVG+1)
REAL_B,INTENT(OUT)    :: PRDELP9(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PLNPR9(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PALPH9(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PLHU9(NPROMNH,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PLHV9(NPROMNH,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PHI9(NPROMA,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PHIF9(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PCP9(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PR9(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PVCRSSA9F(NPROMVC,NFLEVG)
REAL_B,INTENT(OUT)    :: PVCASRS9F(NPROMVC,NFLEVG)
! * Quantities for extrapolations in the SL2TL scheme.
REAL_B,INTENT(OUT)    :: PEDOTT9(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PUNLT9(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PVNLT9(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PTNLT9(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PSPNLT9(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PVWVNLT9(NPROMNH,NSLEVW:NFLEVG)
REAL_B,INTENT(OUT)    :: PCSVDAUXT9(NPROMNH,NFLEVG)
REAL_B,INTENT(OUT)    :: PSPDNLT9(NPROMNH,NFLEVG)
REAL_B,INTENT(OUT)    :: PYNLT9(NPROMNH,NFLEVG)
REAL_B,INTENT(OUT)    :: PNHXT9(NPROMNH,NFLEVG)

REAL_B,INTENT(OUT) ::  PCUNLT9(NPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PCVNLT9(NPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PCTNLT9(NPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PCSPDNLT9(NPROMNH,NFLEVG)
REAL_B,INTENT(OUT) ::  PCVWVNLT9(NPROMNH,NSLEVW:NFLEVG)
REAL_B,INTENT(OUT) ::  PCSPNLT9(NPROMA,NFLEVG)

! * buffers.
REAL_B,INTENT(OUT)    :: PGP(NPROMA,NGP)
REAL_B,INTENT(OUT)    :: PSTOBUF(NPROMA)
REAL_B,INTENT(OUT)    :: PGPNH(NPROMA,NFGPNH)
REAL_B,INTENT(OUT)    :: PGP1(NPROMM,NGPP)
REAL_B,INTENT(OUT)    :: PB2(NPROMA,NFLDSLB2)
REAL_B,INTENT(OUT)    :: PB2AUX(NPROMA,NFLDSLB2AUX)
! * miscellaneous.
REAL_B,INTENT(OUT)    :: PKOZO(NPROMA,NFLEVG*NVCLIS+1)
REAL_B,INTENT(OUT)    :: PQS(NPROMA)
REAL_B,INTENT(OUT)    :: PQICE(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PQLI(NPROMA,NFLEVG)

! * INPUT-TEST:
CHARACTER*6,INTENT(IN):: CDLOCK

!     ------------------------------------------------------------------

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IFLAG, IFLD0, IFLD9, IITFIELDS, INHFIELDS
INTEGER_M :: JFLD, JLEV, JROF

! * LOCAL LOGICAL SCALARS:
LOGICAL :: LLNEWGRP
LOGICAL :: LLPC_CORRECTOR

! * LOCAL REAL ARRAYS:
!     ==== SPECIFIC "LVERCOR=T" QUANTITIES ===
!     ==== COMPUTED IN GPVC... ROUTINES ======
REAL_B :: ZVCMUS0FL(NPROMVC,NFLEVG) ! zonal comp of "rssavnabla mu_s" on lay.
REAL_B :: ZVCMUS0FM(NPROMVC,NFLEVG) ! merid comp of "rssavnabla mu_s" on lay.
REAL_B :: ZVCTS0FL(NPROMVC,NFLEVG)  ! zonal comp of "rssavnabla Ts" on lay.
REAL_B :: ZVCTS0FM(NPROMVC,NFLEVG)  ! merid comp of "rssavnabla Ts" on lay.
REAL_B :: ZVCRSSA9H(NPROMVC,0:NFLEVG)!"rs/a" on interlayers at t-dt.
REAL_B :: ZVCASRS9H(NPROMVC,0:NFLEVG)!"a/rs" on interlayers at t-dt.
!    ==== MISCELLANEOUS ======================
REAL_B :: ZALPH0L(NPROMA,NFLEVG)    ! cf. PALPHL in GPGRXYB (time t).
REAL_B :: ZALPH0M(NPROMA,NFLEVG)    ! cf. PALPHM in GPGRXYB (time t).
REAL_B :: ZALPHPL0L(NPROMA,NFLEVG)  ! cf. PALPHPLL in GPGRXYB (time t).
REAL_B :: ZALPHPL0M(NPROMA,NFLEVG)  ! cf. PALPHPLM in GPGRXYB (time t).
REAL_B :: ZKAP9(NPROMM,NFLEVG)      ! "R/cp" (time t-dt).
REAL_B :: ZLNPR0L(NPROMA,NFLEVG)    ! cf. PLNPRL in GPGRXYB (time t).
REAL_B :: ZLNPR0M(NPROMA,NFLEVG)    ! cf. PLNPRM in GPGRXYB (time t).
REAL_B :: ZNHPRE0L(NPROMNH,NFLEVG)  ! zon comp of "rssavnabla pre" on lay (t).
REAL_B :: ZNHPRE0M(NPROMNH,NFLEVG)  ! mer comp of "rssavnabla pre" on lay (t).
REAL_B :: ZPHI0HL(NPROMA,0:NFLEVG)  ! cf. PHIHL in GPGRGEO (time t-dt).
REAL_B :: ZPHI0HM(NPROMA,0:NFLEVG)  ! cf. PHIHM in GPGRGEO (time t-dt).
REAL_B :: ZPREHYDSPRE0(NPROMA,NFLEVG) ! "prehyd/pre" on layers.
REAL_B :: ZPRE9L(NPROMA)            ! zonal comp of "rssavnabla prehyds" at t-dt
REAL_B :: ZPRE9M(NPROMA)            ! merid comp of "rssavnabla prehyds" at t-dt
REAL_B :: ZRPRE0(NPROMA,NFLEVG)     ! cf. PRPRES in GPXYB (time t).
REAL_B :: ZRPRE0F(NPROMA,NFLEVG)    ! cf. PRPREF in GPCTY (time t).
REAL_B :: ZRPRE9(NPROMA,NFLEVG)     ! cf. PRPRES in GPXYB (time t-dt).
REAL_B :: ZRPRE9F(NPROMA,NFLEVG)    ! cf. PRPREF in GPCTY (time t-dt).
REAL_B :: ZRPP0(NPROMA,NFLEVG)      ! cf. PRPP in GPCTY (time t).
REAL_B :: ZRPP9(NPROMA,NFLEVG)      ! cf. PRPP in GPCTY (time t-dt).
REAL_B :: ZRRED9(NPROMNH,NFLEVG)    ! "R/(1.+Prond)" in NH at t-dt.
REAL_B :: ZRTGR9(NPROMA,NFLEVG)     ! cf. PRTGR in GPXYB (time t-dt).
REAL_B :: ZRT0(NPROMA,NFLEVG)       ! "RT" on layers (time t).
REAL_B :: ZNHPPI0(NPROMA)           ! "p/prehyd" on layers (time t).
REAL_B :: ZNHPPI9(NPROMA)           ! "p/prehyd" on layers (time t-dt).

!     ------------------------------------------------------------------

INTERFACE
#include "sc2rdg.h"
END INTERFACE

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'CPG_GP') CALL ABOR1('CPG_GP: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!
!*       0.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

PVMX(1:NFLEVG)=-999999._JPRB

LLPC_CORRECTOR = LPC_FULL.AND.NCURRENT_ITER>0

!     ------------------------------------------------------------------

!
!*       1.    INTERFACE TO GLOBAL ARRAYS/WORK FILES FOR CASE LDLNHSITER=.F.
!              --------------------------------------------------------------

IF(.NOT.LDLNHSITER) THEN

!*     1.2   READ T-DT VARIABLES.

  IF((.NOT.LDLFSTEP).OR.&
    &(LDFULLIMP.AND.CDCONF == 'T').OR.(LPC_FULL.AND.CDCONF=='S')) THEN
    CALL SC2RDT9(LDFULLIMP,LVERCOR,KSTC,KENDC,KSTGLO&
     &,PDIVT9,PUT9,PVT9,PTT9,PQT9,PO3T9,PLT9,PIT9,PAT9 &
     &,PSVT9,PSPT9 &
     &,PTT9L,PTT9M,PSPT9L,PSPT9M &
     &,PSPDT9,PSVDT9,PSVDAUXT9,PSPDT9L,PSVDT9L,PSPDT9M,PSVDT9M &
     &,PEDOTT9,PVCASRS9F,PUNLT9,PVNLT9,PTNLT9,PSPNLT9,PVWVNLT9,PSPDNLT9,PYNLT9 &
     &,PCUNLT9 ,PCVNLT9 ,PCTNLT9 ,PCSPNLT9 ,PCSPDNLT9 ,PCVWVNLT9 ,PCSVDAUXT9 &
     &,PVORT9,PUT9L,PVT9L,PNHXT9 &
     &,'SC2RDT9')
  ENDIF

  IF( (LPC_FULL.AND.LPC_XIDT).AND.CDCONF=='S' )THEN
    ! JV restore M(t-dt) from ZGPNH  
    CALL SC2RDG(GPNHBUF,KPCT,KSTGLO,KSTC,KENDC,PGPNH)
  ENDIF

!*     1.1  TENDENCY COUPLING FOR SURFACE PRESSURE.

  IF (LTENC.AND..NOT.LTWOTL) THEN
      CALL ABOR1('CPG_GP: ABOR1 CALLED: LTENC.AND..NOT.LTWOTL')
  ENDIF
  IF (NSTEP > 0.AND.LTENC) THEN
       CALL GPTENC(KENDC,KSTGLO,PSPT0,PSPT0L,PSPT0M,&
                 &PSPT9,PSPT9L,PSPT9M)
  ENDIF                 

!*     1.3   PART 2 OF TIME FILTER.

  IF(.NOT.LLPC_CORRECTOR.AND.((.NOT.LDFULLIMP).OR.(CDCONF.NE.'T'))) THEN
    CALL GPTF2(&
     ! --- INPUT ---------------------------------------------------------
     &KST,KEND,LDLFSTEP,&
     ! --- INPUT for P.T0.; INPUT/OUTPUT for P.T9. -----------------------
     &PUT0,PVT0,PTT0,PQT0,PO3T0,PDIVT0,PTT0L,PTT0M,PSVT0,PSPT0,PSPT0L,&
     &PSPT0M,PLT0,PIT0,PAT0,PSPDT0,PSVDT0,PSVDAUXT0,&
     &PSPDT0L,PSVDT0L,PSPDT0M,PSVDT0M,&
     &PUT9,PVT9,PTT9,PQT9,PO3T9,PDIVT9,PTT9L,PTT9M,PSVT9,PSPT9,PSPT9L,&
     &PSPT9M,PLT9,PIT9,PAT9,PSPDT9,PSVDT9,PSVDAUXT9,&
     &PSPDT9L,PSVDT9L,PSPDT9M,PSVDT9M,&
     &PVORT0,PUT0L,PVT0L,PVORT9,PUT9L,PVT9L,&
     ! --- INPUT-TEST ----------------------------------------------------
     &'GPTF2')
 
  ENDIF

ENDIF

!*     1.4   SPONGE AT THE TOP OF THE MODEL (ACADEMIC SIMULATIONS).

IF ( NSPONGE > 0 ) THEN
  CALL GPSPNG(KST,KEND &
   &,POROGL_RE,POROGM_RE,POROGLL_RE,POROGMM_RE,POROGLM_RE &
   &,PSPT0,PSPT0L,PSPT0M &
   &,PUT0,PUT0L,PVT0,PVT0L,PDIVT0,PVORT0 &
   &,PTT0,PTT0L,PTT0M,PQT0,PQT0L,PQT0M &
   &,PO3T0,PO3T0L,PO3T0M &
   &,PLT0,PLT0L,PLT0M &
   &,PIT0,PIT0L,PIT0M &
   &,PAT0 &
   &,PSPDT0,PSPDT0L,PSPDT0M &
   &,PSVDT0,PSVDT0L,PSVDT0M &
   &,PSVT0,PSVT0L,PSVT0M)
ENDIF


!*     1.5   MAP FACTOR AND SURFACE PRESSURE VARIABLES.

POROGL(KST:KEND)=POROGL_RE(KST:KEND)*PGM(KST:KEND)
POROGM(KST:KEND)=POROGM_RE(KST:KEND)*PGM(KST:KEND)
IF(LNHDYN) THEN
  POROGLL(KST:KEND)=POROGLL_RE(KST:KEND)*PGM(KST:KEND)**2
  POROGMM(KST:KEND)=POROGMM_RE(KST:KEND)*PGM(KST:KEND)**2
  POROGLM(KST:KEND)=POROGLM_RE(KST:KEND)*PGM(KST:KEND)**2
ENDIF

IF(.NOT.((ABS(RSTRET-_ONE_) < 1.E-14_JPRB).AND.(NSTTYP == 1))) THEN
  IFLAG=0
  CALL GPMPFC(&
   ! --- INPUT ---------------------------------------------------------
   &LDLNHSITER,KST,KEND,IFLAG,PGM,&
   ! --- INPUT/OUTPUT --------------------------------------------------
   &PUT0,PVT0,PDIVT0,PTT0L,PTT0M,PSPDT0L,PSPDT0M,&
   &PSVDT0L,PSVDT0M,PSVDAUXT0L,PSVDAUXT0M,&
   &PUT9,PVT9,PDIVT9,PTT9L,PTT9M,PSPDT9L,PSPDT9M,PSVDT9L,PSVDT9M,&
   &PUT0L,PVT0L,PVORT0,PQT0L,PQT0M,PO3T0L,PO3T0M,PLT0L,PLT0M,&
   &PIT0L,PIT0M,PSVT0L,PSVT0M,&
   &PVORT9,PUT9L,PVT9L,&
   ! --- INPUT-TEST ----------------------------------------------------
   &'GPMPFC')
ENDIF

CALL GPSPV(CDCONF,LDFULLIMP,LDLNHSITER,LDLADNMI,.FALSE.,KST,KEND,PGM &
        &,PSPT0,PSPT0L,PSPT0M,PSPT9,PSPT9L,PSPT9M &
        &,PZSPT0,PRE0,PZSPT0L,PRE0L,PZSPT0M,PRE0M &
        &,PZSPT9,PRE9,PZSPT9L,ZPRE9L,PZSPT9M,ZPRE9M &
        &,'GPSPV')

IF(.NOT.LDLNHSITER.AND..NOT.(LPC_FULL.AND.CDCONF=='S'))THEN 

!*     1.6   GET SURFACE VARIABLES.

  IF ((LDLDIAB.OR.LSPHLC.OR.LSIMPH.OR.LDLSLPHY).AND.(.NOT.LDLADNMI)) THEN
    CALL SC2RDG(GPPBUF,KPCT,KSTGLO,KSTC,KENDC,PGP)
    PQS(KST:KEND)=_ZERO_
    IF(LDLFSTEP) THEN
      DO JFLD=1,NGPP
        IFLD0=MGP0+JFLD-1
        IFLD9=MGP9+JFLD-1
        PGP(KST:KEND,IFLD9)=PGP(KST:KEND,IFLD0)
      ENDDO
    ENDIF
  ENDIF

!*     1.7   SEMI-LAGRANGIAN MASS FIX.

! * Semi-Lagrangian mass fix, 
!   store data for now, 
!   call gavge after all calls to cpg complete and set XMSPT0.

  IF (LMASCOR) THEN
    DO JROF=KST,KEND
      PSTOBUF(JROF)=EXP(PSPT0(JROF))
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
     &XPNUDG,&
     &PGP(1,MVUST),&
     &PGP(1,MTRENU0),PGP(1,MTSLNU0),PGP(1,MWRENU0),&
     &PGP(1,MQLINU0),PGP(1,MFSNNU0),&
     &PGP(1,MVFITM) ,PGP(1,MVFALBF),PGP(1,MVFEMISF),&
     &PGP(1,MVFZ0F) ,PGP(1,MVVZ0H) ,PGP(1,MVVD2),&
     &PGP(1,MVVIVEG))
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!
!*       2.    INTERFACE TO GLOBAL ARRAYS/WORK FILES FOR CASE LDLNHSITER=.T.
!              --------------------------------------------------------------

!*     2.1   NHS ITERATION: BUFFER + TRAJECTORY.

IF (LDLNHSITER) THEN

  ! * get PGPNH:
  CALL SC2RDG(GPNHBUF,KPCT,KSTGLO,KSTC,KENDC,PGPNH)

  IF (LTRAJNH) THEN
    IF (LNHDYN.AND.LPC_OLD) THEN
      ! * write trajectory:
      IITFIELDS=13*NFLEVG+1
      CALL WRITTRAJM(NSTEP,KST,KEND,KSTGLO,KPCT,IITFIELDS,&
       &PUT0,PVT0,PTT0,PSVDT0,PGPNH(1,KGPN3Y),PGPNH(1,KGPNRR),&
       &PGPNH(1,KGPNGL),PGPNH(1,KGPNGM),PGPNH(1,KGPNWW),&
       &PVORT0,PDIVT0,PUT0L,PVT0L,PSPT0)
    ELSEIF( LPC_NOTR )THEN
      ! * JV LTRAJNH and LPC_NOTR is not coded yet
    ENDIF
  ENDIF
  IF( LPC_NOTR )THEN
    CALL ESTR_READ(KST,KEND,PGPNH &
     &,PB2(1,MSLB2PCU1) ,PB2(1,MSLB2PCV1) ,PB2(1,MSLB2PCT1) &
     &,PB2(1,MSLB2PCPD1),PB2(1,MSLB2PCVD1),PB2(1,MSLB2PCSP1) )
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!
!*       3.    INITIALISE AUXILIARY VARIABLES FOR CASE LDLNHSITER=.F.
!              ------------------------------------------------------

! HERE CODE IS NOT CHANGED BUT IT IS ORGANIZED RATHER 
! ACCORDING TIME LEVEL THAN WHAT IS CALCULATED

!---------------------------------------------------
!      3.1   JV    TIME t0 CALCULATIONS
!---------------------------------------------------

!*     3.1.1 COMPUTE HALF-LAYER HYDROSTATIC PRESSURE.

CALL GPPREH(NPROMA,KST,KEND,NFLEVG,VAH,VBH,PRE0)

!*     3.1.2 COMPUTE AUXILIARY ARRAYS RELATED TO THE VERTICAL
!            AND FULL-LAYER HYDROSTATIC PRESSURE.

CALL GPXYB(NPROMA,KST,KEND,NFLEVG,VDELB,VC &
        &,PRE0,PDELP0(1,1),PRDELP0,PLNPR0,PALPH0,PRTGR0 &
        &,ZRPRE0,ZRPP0 &
        &)
CALL GPPREF(NPROMA,KST,KEND,NFLEVG,VAH,VBH,PALPH0,PRE0,PRE0F)

IF (.NOT.(LDLNHSITER.AND.LPC_OLD)) THEN

  IF(LVERTFE) THEN
    DO JLEV=1,NFLEVG
      DO JROF=KST,KEND
        ZRPRE0F(JROF,JLEV)=_ONE_/PRE0F(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF
  CALL GPGRXYB(NPROMA,KST,KEND,NFLEVG,VC,VBH &
   & ,PRE0L,PRE0M,PRDELP0,ZRPRE0,ZRPP0,PLNPR0,PALPH0,PRTGR0 &
   & ,ZLNPR0L,ZLNPR0M,ZALPH0L,ZALPH0M,ZALPHPL0L,ZALPHPL0M &
   & ,'GPGRXYB')

!*     3.1.3 COMPUTE "R", "cp" AND "kappa".

  CALL GPRCP(NPROMA,KST,KEND,NFLEVG,PQT0,PIT0,PLT0,PCP0,PR0,PKAP0)

!*     3.1.4 COMPUTE QUANTITIES NECESSARY FOR OPTION LVERCOR=.T..

  IF (LVERCOR) THEN
    CALL GPVCTS(NPROMVC,KST,KEND,NFLEVG &
     & ,PRTGR0,PRE0F,PRE0L,PRE0M &
     & ,PVCTS0F,ZVCTS0FL,ZVCTS0FM &
     & ,'GPVCTS')
    CALL GPVCRS(NPROMVC,KST,KEND,NFLEVG &
     & ,PRE0F,PRE0,PVCRSSA0F,PVCRSSA0H,PVCASRS0F,PVCASRS0H &
     & ,'GPVCRS')
    CALL GPGRVCRS(NPROMVC,KST,KEND,NFLEVG &
     & ,PRTGR0,PRE0F,PRE0L,PRE0M &
     & ,PVCRSSA0FL,PVCRSSA0FM &
     & ,'GPGRVCRS') 
    CALL GPVCMUS(NPROMVC,KST,KEND,NFLEVG &
     & ,PRCORIC,PGNORDL,PGNORDM,PVCASRS0F,PUT0,PVT0 &
     & ,PVCMUS0F &
     & ,'GPVCMUS')
    CALL GPGRVCMUS(NPROMVC,KST,KEND,NFLEVG &
     & ,PRCORIC,PGNORDL,PGNORDM,PGNORDLCL,PGNORDMCL,PGNORDMCM,PRATATH,PRATATX &
     & ,PUT0,PVT0,PUT0L,PVT0L,PDIVT0,PVORT0 &
     & ,PVCASRS0F,PVCRSSA0FL,PVCRSSA0FM &
     & ,ZVCMUS0FL,ZVCMUS0FM &
     & ,'GPGRVCMUS')
  ELSE
    PVCTS0F(1:NPROMVC,1:NFLEVG)=_ZERO_
    ZVCTS0FL(1:NPROMVC,1:NFLEVG)=_ZERO_
    ZVCTS0FM(1:NPROMVC,1:NFLEVG)=_ZERO_
    PVCRSSA0F(1:NPROMVC,1:NFLEVG)=_ONE_
    PVCRSSA0FL(1:NPROMVC,1:NFLEVG)=_ZERO_
    PVCRSSA0FM(1:NPROMVC,1:NFLEVG)=_ZERO_
    PVCRSSA0H(1:NPROMVC,0:NFLEVG)=_ONE_
    PVCASRS0F(1:NPROMVC,1:NFLEVG)=_ONE_
    PVCASRS0H(1:NPROMVC,0:NFLEVG)=_ONE_
    PVCMUS0F(1:NPROMVC,1:NFLEVG)=_ZERO_
    ZVCMUS0FL(1:NPROMVC,1:NFLEVG)=_ZERO_
    ZVCMUS0FM(1:NPROMVC,1:NFLEVG)=_ZERO_
    IF (LSLAG.AND.LTWOTL) THEN
      PVCASRS9F(1:NPROMVC,1:NFLEVG)=_ONE_
    ENDIF
  ENDIF

!*     3.1.5 COMPUTE QUANTITIES FOR NH MODEL.

  IF (LNHDYN) THEN

    DO JLEV=1,NFLEVG

      IF (NPDVAR==0) THEN
        ZNHPPI0(KST:KEND) = _ONE_+PSPDT0(KST:KEND,JLEV)*SITLAF(JLEV) &
         &/PRE0F(KST:KEND,JLEV)
      ELSEIF (NPDVAR==1) THEN
        ZNHPPI0(KST:KEND) = _ONE_+PSPDT0(KST:KEND,JLEV)
      ELSEIF (NPDVAR==2) THEN
        ZNHPPI0(KST:KEND) = EXP(PSPDT0(KST:KEND,JLEV))
      ENDIF
      PRRED0(KST:KEND,JLEV) = PR0(KST:KEND,JLEV)/ZNHPPI0(KST:KEND)
      PRTR0(KST:KEND,JLEV) = PRRED0(KST:KEND,JLEV)*PTT0(KST:KEND,JLEV)
      ZPREHYDSPRE0(KST:KEND,JLEV)=_ONE_/ZNHPPI0(KST:KEND)
      ! not yet coded for ZNHPRE0L and ZNHPRE0M.

    ENDDO

  ELSE

    ZPREHYDSPRE0(1:NPROMA,1:NFLEVG)=_ONE_
    ZNHPRE0L(1:NPROMNH,1:NFLEVG)=_ZERO_
    ZNHPRE0M(1:NPROMNH,1:NFLEVG)=_ZERO_

  ENDIF

!*     3.1.6 COMPUTATION OF SOME VERTICAL VELOCITIES.
!*           Solve continuity equation
!            Computation of the vertical velocities "etapt (d prehyd / d eta)"
!            "omega/prehyd" and "W".

  CALL GPCTY(LVERCOR,NPROMA,NPROMVC,KST,KEND,NFLEVG,VDELB,VBH &
   &,PUT0,PVT0,PDIVT0,PEVT0,LRUBC &
   &,PDELP0(1,1),PRDELP0,PLNPR0,PALPH0,PRTGR0,PRE0L,PRE0M &
   &,PVCRSSA0F,PVCRSSA0H,PVCASRS0F,PVCASRS0H,PVCRSSA0FL,PVCRSSA0FM &
   &,PEVEL0,PVVEL0,PSDIV0,PSDVBC0,PDIVP0,ZRPRE0F &
   &,'GPCTY')
  PSDFI0(KST:KEND,0:NFLEVG)=PSDVBC0(KST:KEND,0:NFLEVG)
  IF (LVERCOR) THEN
    CALL GPVCW(NPROMVC,KST,KEND,NFLEVG,PVCTS0F,PVVEL0,PVCW0F,'GPVCW')
  ELSE
    PVCW0F(1:NPROMVC,1:NFLEVG)=_ZERO_
  ENDIF

!*     3.1.7 COMPUTES "RT" AND ITS GRADIENT.

  CALL GPRT(LSPRT,NPROMA,KST,KEND,NFLEVG,RD,RV,&
   &PR0,PTT0,PTT0L,PTT0M,PQT0L,PQT0M,ZRT0,PRT0L,PRT0M,'GPRT')

!*     3.1.8 COMPUTES THE GEOPOTENTIAL HEIGHT "gz" AND ITS GRADIENT.

! * "gz" on layers and interlayers.

  PHI0(KST:KEND,NFLEVG)=POROG(KST:KEND)

  IF(LNHDYN) THEN
    CALL GPGEO(NPROMA,KST,KEND,NFLEVG,PHI0,PHIF0,PTT0,PRRED0,PLNPR0,PALPH0)
  ELSE
    CALL GPGEO(NPROMA,KST,KEND,NFLEVG,PHI0,PHIF0,PTT0,PR0,PLNPR0,PALPH0)
  ENDIF

! * "rssavnabla gz" on layers and interlayers.

  IF (.NOT.LNHDYN) THEN
! To be used later also for non hydrostatic model; currently coded and called
! for hydrostatic model only. For NH model there is probably a subset of the
! "gpgrgeo" code in "gnhgrp" with storage in (ZGPHL,ZGPHM) => to be merged
! later. For hyd model, output is needed in "cpdyddh".
    CALL GPGRGEO(LNHDYN &
     & ,NPROMA,KST,KEND,NFLEVG &
     & ,ZPREHYDSPRE0,PTT0,PR0,PRT0L,PRT0M,PRE0L,PRE0M &
     & ,PLNPR0,ZLNPR0L,ZLNPR0M,PALPH0,ZALPH0L,ZALPH0M &
     & ,PRTGR0,ZNHPRE0L,ZNHPRE0M &
     & ,POROGL,POROGM &
     & ,PHI0FL,PHI0FM,ZPHI0HL,ZPHI0HM &
     & ,'GPGRGEO')
  ENDIF

!*     3.1.9 COMPUTES KINETIC ENERGY.

  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      PKENE0(JROF,JLEV)=_HALF_*(PUT0(JROF,JLEV)**2+PVT0(JROF,JLEV)**2)
    ENDDO
  ENDDO

!*     3.1.10 COMPUTES HALF-LEVEL WINDS FOR NH MODEL.

  IF(LNHDYN) THEN
    CALL GPHLWI(NPROMA,KST,KEND,PLNPR0,PALPH0,PWW0,'GPHLWI')

    CALL GPHLUV(NPROMA,KST,KEND,PUT0,PVT0,PLHU0,PLHV0,PWW0 &
     &,POROGL,POROGM,POROGLL,POROGMM,POROGLM &
     &,PVORT0,PDIVT0,PUT0L,PVT0L &
     &,PALPH0,PTT0,PRRED0,'GPHLUV')
  ENDIF

!*     3.1.11 COMPUTES MAX["(real wind)*(map factor)*(a/rs)"].

  IF (.NOT.LSLAG) THEN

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

  IF(LNHDYN) THEN

    CALL GNHGRP(NPROMA,KST,KEND,NFLEVG,VC,VBH &
     &,PRTR0,PRT0L,PRT0M,PRE0L,PRE0M &
     &,ZRPP0,PLNPR0,PALPH0,PRE0,POROGL,POROGM &
     &,PRE0F,POROGLL,POROGMM,POROGLM &
     &,PSPDT0L,PSPDT0M &
     &,PVORT0,PDIVT0,PSVDT0,PSVDT0L,PSVDT0M &
     &,PSVDAUXT0,PSVDAUXT0L,PSVDAUXT0M &
     &,PUT0,PUT0L,PVT0,PVT0L,PSPDT0 &
     &,PRDELP0,PTT0,PTT0L,PTT0M,PRTGR0 &
     &,SITLAF,SIDPHI,SITLAH &
     &,PSGRTL,PSGRTM,PGPHL,PGPHM,PGRAWL,PGRAWM,'GNHGRP')

  ELSE

    LLNEWGRP=LVERCOR 
    CALL GPGRP(LLNEWGRP,LVERCOR &
     &,NPROMA,NPROMVC,KST,KEND,NFLEVG,VC,VBH &
     &,ZRT0,PRT0L,PRT0M,PRE0L,PRE0M &
     &,ZRPRE0,ZRPP0,PLNPR0,ZLNPR0L,ZLNPR0M,PALPH0,ZALPHPL0L,ZALPHPL0M &
     &,POROGL,POROGM &
     &,PVCTS0F,ZVCTS0FL,ZVCTS0FM,PVCMUS0F,ZVCMUS0FL,ZVCMUS0FM &
     &,PSGRTL,PSGRTM,ZRPRE0F &
     &,'GPGRP')

  ENDIF

ENDIF

!---------------------------------------------------
!      3.2   JV    TIME t9 CALCULATIONS
!---------------------------------------------------

IF(.NOT.LDLNHSITER.AND..NOT.LTWOTL.AND..NOT.(LPC_FULL.AND.CDCONF=='S')) THEN

!*     3.2.1 COMPUTE HALF-LAYER HYDROSTATIC PRESSURE.

  CALL GPPREH(NPROMA,KST,KEND,NFLEVG,VAH,VBH,PRE9)

!*     3.2.2 COMPUTE AUXILIARY ARRAYS RELATED TO THE VERTICAL
!            AND FULL-LAYER HYDROSTATIC PRESSURE.

  CALL GPXYB(NPROMA,KST,KEND,NFLEVG,VDELB,VC &
   &,PRE9,PDELP9(1,1),PRDELP9,PLNPR9,PALPH9,ZRTGR9 &
   &,ZRPRE9,ZRPP9 &
   &)
  CALL GPPREF(NPROMA,KST,KEND,NFLEVG,VAH,VBH,PALPH9,PRE9,PRE9F)

  IF(LVERTFE) THEN
    DO JLEV=1,NFLEVG
      DO JROF=KST,KEND
        ZRPRE9F(JROF,JLEV)=_ONE_/PRE9F(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF

!*     3.2.3 COMPUTE "R", "cp" AND "kappa".

  IF(LDLDIAB.OR.LSIMPH) THEN
    CALL GPRCP(NPROMA,KST,KEND,NFLEVG,PQT9,PIT9,PLT9,PCP9,PR9,ZKAP9)
  ENDIF

!*     3.2.4 COMPUTE QUANTITIES NECESSARY FOR OPTION LVERCOR=.T..

  IF(LVERCOR)THEN
    IF (LSLAG.AND.LADVFW) THEN
      CALL GPVCRS(NPROMVC,KST,KEND,NFLEVG &
       & ,PRE9F,PRE9,PVCRSSA9F,ZVCRSSA9H,PVCASRS9F,ZVCASRS9H &
       & ,'GPVCRS')
    ENDIF
  ELSE
    IF (LSLAG) THEN
      PVCRSSA9F(1:NPROMVC,1:NFLEVG)=_ONE_
      ZVCRSSA9H(1:NPROMVC,0:NFLEVG)=_ONE_
      PVCASRS9F(1:NPROMVC,1:NFLEVG)=_ONE_
      ZVCASRS9H(1:NPROMVC,0:NFLEVG)=_ONE_
    ENDIF
  ENDIF

!*     3.2.5 COMPUTE QUANTITIES FOR NH MODEL.

  IF((LDLDIAB.OR.LSIMPH)) THEN
    IF (LNHDYN) THEN
      DO JLEV=1,NFLEVG
  
        IF (NPDVAR==0) THEN
          ZNHPPI9(KST:KEND) = _ONE_+PSPDT9(KST:KEND,JLEV)*SITLAF(JLEV) &
           &/PRE9F(KST:KEND,JLEV)
        ELSEIF (NPDVAR==1) THEN
          ZNHPPI9(KST:KEND) = _ONE_+PSPDT9(KST:KEND,JLEV)
        ELSEIF (NPDVAR==2) THEN
          ZNHPPI9(KST:KEND) = EXP(PSPDT9(KST:KEND,JLEV))
        ENDIF
        ZRRED9(KST:KEND,JLEV) = PR9(KST:KEND,JLEV)/ZNHPPI9(KST:KEND)
  
      ENDDO
    ENDIF
  ENDIF

!*     3.2.8 COMPUTES THE GEOPOTENTIAL HEIGHT "gz" AND ITS GRADIENT.

! * "gz" on layers and interlayers.

  IF((LDLDIAB.OR.LSIMPH)) THEN
    PHI9(KST:KEND,NFLEVG)=POROG(KST:KEND)
    IF(LNHDYN) THEN
      CALL GPGEO(NPROMA,KST,KEND,NFLEVG,PHI9,PHIF9,PTT9,ZRRED9,PLNPR9,PALPH9)
    ELSE
      CALL GPGEO(NPROMA,KST,KEND,NFLEVG,PHI9,PHIF9,PTT9,PR9,PLNPR9,PALPH9)
    ENDIF
  ENDIF

!*     3.2.10 COMPUTES HALF-LEVEL WINDS FOR NH MODEL.

  IF(LNHDYN) THEN
    CALL GPHLUV(NPROMA,KST,KEND,PUT9,PVT9,PLHU9,PLHV9,PWW0 &
     &,POROGL,POROGM,POROGLL,POROGMM,POROGLM &
     &,PVORT9,PDIVT9,PUT9L,PVT9L &
     &,PALPH9,PTT9,ZRRED9,'GPHLUV')
  ENDIF

ENDIF


!     ------------------------------------------------------------------

!
!*       4.    INITIALISE AUXILIARY VARIABLES FOR CASE LDLNHSITER=.T.
!              ------------------------------------------------------

IF (LDLNHSITER.AND.(LNHDYN.AND.LPC_OLD)) THEN

  CALL GPHLUV(NPROMA,KST,KEND,PUT0,PVT0,PLHU0,PLHV0,PGPNH(1,KGPNWW) &
   &,POROGL,POROGM,POROGLL,POROGMM,POROGLM &
   &,PVORT0,PDIVT0,PUT0L,PVT0L &
   &,PALPH0,PTT0,PGPNH(1,KGPNRR),'GPHLUV')

ENDIF

!     ------------------------------------------------------------------

!
!*       5.    TIME DIMENSION (CASE LDLNHSITER=.F. ONLY).
!              ------------------------------------------

IF (.NOT.(LDLNHSITER.AND.LPC_OLD)) THEN

  CALL GPINISLB(&
   ! --- INPUT ---------------------------------------------------------
   & CDCONF,KST,KEND,LDLADNMI,PLS,PLSAMV,PTE &
   &,PUT0,PVT0,PTT0,PQT0,PO3T0,PLT0,PIT0,PAT0 &
   &,PSPDT0,PSVDT0,PSVDAUXT0,PSVT0,PZSPT0 &
   &,PUT9,PVT9,PTT9,PQT9,PO3T9,PLT9,PIT9,PAT9 &
   &,PSPDT9,PSVDT9,PSVDAUXT9,PSVT9,PZSPT9 &
   &,ZRT0,PVVEL0,PRE0F &
   ! --- OUTPUT --------------------------------------------------------
   &,PB2(1,MSLB2U1),PB2(1,MSLB2V1),PB2(1,MSLB2T1) &
   &,PB2(1,MSLB2Q1),PB2(1,MSLB2O31),PB2(1,MSLB2L1) &
   &,PB2(1,MSLB2I1),PB2(1,MSLB2A1) &
   &,PB2(1,MSLB2PD1),PB2(1,MSLB2VD1) &
   &,PB2AUX(1,MSLB2VDAUX1),PB2(1,MSLB2SV1) &
   &,PB2(1,MSLB2SP1) &
   &,PB2(1,MSLB2U0),PB2(1,MSLB2V0),PB2(1,MSLB2T0) &
   &,PB2(1,MSLB2SP0) &
   &,PB2(1,MSLB2VVEL),PQICE,PQLI &
   ! --- INPUT-TEST ----------------------------------------------------
   &,'GPINISLB')

  IF (LSLAG.AND.LVERCOR) THEN
    CALL GPINISLB2VC(KST,KEND,PB2(1,MSLB2VCVWEI))
  ENDIF

ENDIF

IF (.NOT.LDLNHSITER.AND..NOT.(LPC_FULL.AND.CDCONF=='S')) THEN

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

!
!*       6.    STORE T9 ARRAYS FOR NH TRAJECTORY (CASE LDLNHSITER=.F. ONLY).
!              -------------------------------------------------------------

IF (LNHDYN.AND.LTRAJNH.AND.(.NOT.LDLNHSITER)) THEN
  INHFIELDS=NG3NH95*NFLEVG+1
  CALL WRNHTRAJM(NSTEP,KST,KEND,KSTGLO,KPCT,INHFIELDS,&
    &PSPDT9,PSVDT9,PVORT9,PDIVT9,PUT9L,PVT9L,&
    &PUT9,PVT9,PTT9,PSPT9)
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CPG_GP
