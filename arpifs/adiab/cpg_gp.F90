SUBROUTINE CPG_GP( &
!---------------------------------------------------------------------
! - INPUT .
 & CDCONF, &
 & KST,KEND,KSTC,KENDC,KPCT,KSTGLO, &
 & KGPN3Y,KGPNRR,KGPNGL,KGPNGM,KGPNWW, &
 & LDLNHSITER,LDLFSTEP,LDLDIAB,LDLSLPHY,LDLADNMI, &
 & PTE, &
 & PGM,PGNORDL,PGNORDM,PRCORIC, &
 & PGNORDLCL,PGNORDMCL,PGNORDMCM, &
 & PRATATX,PRATATH,POROG, &
 & POROGL_RE,POROGM_RE,POROGLL_RE,POROGMM_RE,POROGLM_RE, &
 & PGFL, &
!---------------------------------------------------------------------
! - INPUT/OUTPUT .
 & PVMX, &
 & PGMV,PGMVS, &
!---------------------------------------------------------------------
! - OUTPUT .
 & POROGL,POROGM, &
 & POROGLL,POROGMM,POROGLM, &
 & PZSPT0,PZSPT0L,PZSPT0M, &
 & PRE0,PRE0L,PRE0M,PRE0F, &
 & PDELP0,PRDELP0,PLNPR0,PALPH0, &
 & PLHU0,PLHV0, &
 & PHI0,PHIF0,PHI0FL,PHI0FM, &
 & PCP0,PR0,PRTGR0, &
 & PKAP0,PRRED0,PRTR0, &
 & PEVEL0,PVVEL0,PSDVBC0,PKENE0, &
 & PSGRTL,PSGRTM,PGPHL,PGPHM,&
 & PGRAWL,PGRAWM, &
 & PSDIV0,PDIVP0,PSDFI0,&
 & PRT0L,PRT0M,PWW0, &
 & PVCRSSA0F,PVCRSSA0FL,PVCRSSA0FM, &
 & PVCRSSA0H,PVCASRS0F,PVCASRS0H, &
 & PVCTS0F,PVCMUS0F,PVCW0F, &
 & PZSPT9,PZSPT9L,PZSPT9M, &
 & PRE9,PRE9F,&
 & PDELP9,PRDELP9,PLNPR9,PALPH9, &
 & PLHU9,PLHV9, &
 & PHI9,PHIF9,PCP9,PR9, &
 & PVCRSSA9F, &
 !---- iterative schemes arrays ( jv, 03/2002) ---
 !------------------------------------------------
 & PGP,PSTOBUF,PGPNH,PGP1,&
 & PB2,PB2AUX, &
 & PGMVT1,PGMVT1S,PGFLT1, &
 & PKOZO,&
 & PQS,PQICE,PQLI, &
!---------------------------------------------------------------------
! - INPUT-TEST .
 & CDLOCK)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   ,NPROMM   ,NPROMNH  ,&
            &NPROMVC  ,NFGPNH  ,NSLEVW
USE YOMCT0   , ONLY : LSLAG    ,LTWOTL   ,LSPRT    ,LNHDYN   ,LVERCOR  ,&
            &LRUBC ,LPC_NOTR , LPC_OLD, LPC_FULL ,LPC_XIDT, LTENC,LFULLIMP
USE YOMCT3   , ONLY : NSTEP
USE YOMCST   , ONLY : RD       ,RV
USE YOMDYN   , ONLY : SITLAH   ,SITLAF   ,SIDPHI   ,LADVFW   ,NCURRENT_ITER
USE YOMDYNA  , ONLY : NPDVAR
USE YOMGEM   , ONLY : VBH      ,VAH      ,VC       ,VDELB    ,NSTTYP   ,&
            &RSTRET
USE YOMSC2   , ONLY : NFLDSLB1 ,NFLDSLB2
USE YOMGPPB  , ONLY : GPPBUF
USE YOM_YGFL , ONLY : YGFL, YQ, YL, YI, YO3,YA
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
USE PTRSLB2  , ONLY : &
            &MSLB2VVEL,&
            &MSLB2VCVWEI,&
            &MSLB2PCU1 ,MSLB2PCV1 ,MSLB2PCT1 ,&
            &MSLB2PCPD1,MSLB2PCVD1,MSLB2PCSP1
USE YOMAUX   , ONLY : NFLDSLB2AUX, MSLB2VDAUX1
USE YOMGMV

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
!        LDLFSTEP  : .T.: first time-step?
!        LDLDIAB   : .T. if complete physics is activated.
!        LDLSLPHY  : .T.: split physics activated.
!        LDLADNMI  : .T. if adiabatic NNMI iteration.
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
!        PGFL      : unified_treatment grid-point fields at t

!     INPUT/OUTPUT:
!     -------------
!        PVMX      : max of | |horizontal wind|/rs |.
!        PGMV      : upper air GMV variables at time t and t-dt.
!        PGMVS     : surface GMV variables at time t and t-dt.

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
!        PDIVP0    : "rssavnabla( (rs/a) * vec(V) * (Delta prehyd) )" on layers.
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
!        PZSPT9    : the same as PSPT9.
!        PZSPT9L   : zonal component of "rssavnabla ln(prehyds)" at t-dt.
!        PZSPT9M   : meridian component of "rssavnabla ln(prehyds)" at t-dt.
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
!        PGP       : surface fields.
!        PSTOBUF   : auxiliary buffer to store surface hydrostatic pressure.
!        PGPNH     : buffer containing some fields used only in the NH model.
!        PGP1      : surface fields at t+dt.
!        PB2       : "SLB2" buffer.
!        PB2AUX    : auxiliary "SLB2" buffer.
!        PGMVT1    : upper air GMV variables at t+dt.
!        PGMVT1S   : surface GMV variables at t+dt.
!        PGFLT1    : GFL variables at t+dt.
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
!      Modified 2003-07-17 C. Fischer - psvdauxt0* come from pgmv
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
LOGICAL,INTENT(IN)    :: LDLFSTEP
LOGICAL,INTENT(IN)    :: LDLDIAB
LOGICAL,INTENT(IN)    :: LDLSLPHY
LOGICAL,INTENT(IN)    :: LDLADNMI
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
! * t quantities.
REAL_B,INTENT(INOUT)  :: PGFL(NPROMA,NFLEVG,YGFL%NDIM)

! * INPUT/OUTPUT:
! * geographical quantities.
REAL_B,INTENT(INOUT)  :: PVMX(NFLEVG)
! * t quantities.
REAL_B,INTENT(INOUT)  :: PGMV(NPROMA,NFLEVG,NDIMGMV)
REAL_B,INTENT(INOUT)  :: PGMVS(NPROMA,NDIMGMVS)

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
REAL_B,INTENT(OUT)    :: PZSPT9(NPROMA)
REAL_B,INTENT(OUT)    :: PZSPT9L(NPROMA)
REAL_B,INTENT(OUT)    :: PZSPT9M(NPROMA)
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

! * buffers.
REAL_B,INTENT(OUT)    :: PGP(NPROMA,NGP)
REAL_B,INTENT(OUT)    :: PSTOBUF(NPROMA)
REAL_B,INTENT(OUT)    :: PGPNH(NPROMA,NFGPNH)
REAL_B,INTENT(OUT)    :: PGP1(NPROMM,NGPP)
REAL_B,INTENT(OUT)    :: PB2(NPROMA,NFLDSLB2)
REAL_B,INTENT(OUT)    :: PB2AUX(NPROMA,NFLDSLB2AUX)
REAL_B,INTENT(OUT)    :: PGFLT1(NPROMA,NFLEVG,YGFL%NDIM1)
REAL_B,INTENT(OUT)    :: PGMVT1(NPROMA,NFLEVG,YT1%NDIM)
REAL_B,INTENT(OUT)    :: PGMVT1S(NPROMA,YT1%NDIMS)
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
INTEGER_M :: ILEVU,ILEVV,ISPDT0,ITT0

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

! * LOCAL REAL SCALARS:
REAL_B :: ZDUM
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


LLPC_CORRECTOR = LPC_FULL.AND.NCURRENT_ITER>0

!     ------------------------------------------------------------------

!
!*       1.    INTERFACE TO GLOBAL ARRAYS/WORK FILES FOR CASE LDLNHSITER=.F.
!              --------------------------------------------------------------

IF(.NOT.LDLNHSITER) THEN


  IF( (LPC_FULL.AND.LPC_XIDT).AND.CDCONF=='S' )THEN
    ! JV restore M(t-dt) from ZGPNH  
    CALL SC2RDG(GPNHBUF,KPCT,KSTGLO,KSTC,KENDC,PGPNH)
  ENDIF

!*     1.1  TENDENCY COUPLING FOR SURFACE PRESSURE.

  IF (LTENC.AND..NOT.LTWOTL) THEN
    CALL ABOR1('CPG_GP: ABOR1 CALLED: LTENC.AND..NOT.LTWOTL')
  ENDIF
  IF (NSTEP > 0.AND.LTENC) THEN
    CALL GPTENC(KENDC,KSTGLO,PGMVS(1,YT0%MSP),&
     &PGMVS(1,YT0%MSPL),PGMVS(1,YT0%MSPM),&
     &PGMVS(1,YT9%MSP),PGMVS(1,YT9%MSPL),PGMVS(1,YT9%MSPM))
  ENDIF                 

!*     1.3   PART 2 OF TIME FILTER.

  IF(.NOT.LLPC_CORRECTOR.AND.((.NOT.LFULLIMP).OR.(CDCONF.NE.'T'))) THEN
    CALL GPTF2(&
     ! --- INPUT ---------------------------------------------------------
     &KST,KEND,LDLFSTEP,&
     ! --- INPUT for P.T0.; INPUT/OUTPUT for P.T9. -----------------------
     &PGMV,PGMVS,PGFL,&
     ! --- INPUT-TEST ----------------------------------------------------
     &'GPTF2')
 
  ENDIF

ENDIF

!*     1.4   SPONGE AT THE TOP OF THE MODEL (ACADEMIC SIMULATIONS).

IF ( NSPONGE > 0 ) THEN
  CALL GPSPNG(KST,KEND &
   &,POROGL_RE,POROGM_RE,POROGLL_RE,POROGMM_RE,POROGLM_RE &
   &,PGMVS(1,YT0%MSP),PGMVS(1,YT0%MSPL),PGMVS(1,YT0%MSPM) &
   &,PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MUL),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MVL) &
   &,PGMV(1,1,YT0%MDIV),PGMV(1,1,YT0%MVOR) &
   &,PGMV(1,1,YT0%MT),PGMV(1,1,YT0%MTL),PGMV(1,1,YT0%MTM) &
   &,PGFL(1,1,YQ%MP),PGFL(1,1,YQ%MPL),PGFL(1,1,YQ%MPM) &
   &,PGFL(1,1,YO3%MP),PGFL(1,1,YO3%MPL),PGFL(1,1,YO3%MPM) &
   &,PGFL(1,1,YL%MP),PGFL(1,1,YL%MPL),PGFL(1,1,YL%MPM) &
   &,PGFL(1,1,YI%MP),PGFL(1,1,YI%MPL),PGFL(1,1,YI%MPM) &
   &,PGFL(1,1,YA%MP) &
   &,PGMV(1,1,YT0%MSPD),PGMV(1,1,YT0%MSPDL),PGMV(1,1,YT0%MSPDM) &
   &,PGMV(1,1,YT0%MSVD),PGMV(1,1,YT0%MSVDL),PGMV(1,1,YT0%MSVDM) &
   &,ZDUM,ZDUM,ZDUM)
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
   &PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MDIV),&
   &PGMV(1,1,YT0%MTL),PGMV(1,1,YT0%MTM),&
   &PGMV(1,1,YT0%MSPDL),PGMV(1,1,YT0%MSPDM),&
   &PGMV(1,1,YT0%MSVDL),PGMV(1,1,YT0%MSVDM),PGMV(1,1,YAUX%MSVDAUXL),PGMV(1,1,YAUX%MSVDAUXM),&
   &PGMV(1,1,YT9%MU)   ,PGMV(1,1,YT9%MV)   ,PGMV(1,1,YT9%MDIV),&
   &PGMV(1,1,YT9%MTL)  ,PGMV(1,1,YT9%MTM)  ,PGMV(1,1,YT9%MSPDL),&
   &PGMV(1,1,YT9%MSPDM),PGMV(1,1,YT9%MSVDL),PGMV(1,1,YT9%MSVDM),&
   &PGMV(1,1,YT0%MUL),PGMV(1,1,YT0%MVL),PGMV(1,1,YT0%MVOR),&
   &PGMV(1,1,YT9%MUL),PGMV(1,1,YT9%MVL),PGMV(1,1,YT9%MVOR),&
   &PGFL,&
   ! --- INPUT-TEST ----------------------------------------------------
   &'GPMPFC')
ENDIF

CALL GPSPV(CDCONF,LFULLIMP,LDLNHSITER,LDLADNMI,.FALSE.,KST,KEND,PGM &
 &,PGMVS(1,YT0%MSP),PGMVS(1,YT0%MSPL),PGMVS(1,YT0%MSPM)&
 &,PGMVS(1,YT9%MSP),PGMVS(1,YT9%MSPL),PGMVS(1,YT9%MSPM) &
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
       &PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),PGMV(1,1,YT0%MSVD),&
       &PGPNH(1,KGPN3Y),PGPNH(1,KGPNRR),&
       &PGPNH(1,KGPNGL),PGPNH(1,KGPNGM),PGPNH(1,KGPNWW),&
       &PGMV(1,1,YT0%MVOR),PGMV(1,1,YT0%MDIV),&
       &PGMV(1,1,YT0%MUL),PGMV(1,1,YT0%MVL),&
       &PGMVS(1,YT0%MSP))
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
        &,ZRPRE0,ZRPP0)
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

  CALL GPRCP(NPROMA,KST,KEND,NFLEVG,&
   &PGFL(1,1,YQ%MP),PGFL(1,1,YI%MP),PGFL(1,1,YL%MP),&
   &PCP0,PR0,PKAP0)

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
     & ,PRCORIC,PGNORDL,PGNORDM,PVCASRS0F,PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV) &
     & ,PVCMUS0F &
     & ,'GPVCMUS')
    CALL GPGRVCMUS(NPROMVC,KST,KEND,NFLEVG &
     & ,PRCORIC,PGNORDL,PGNORDM,PGNORDLCL,PGNORDMCL,PGNORDMCM,PRATATH,PRATATX &
     & ,PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MUL),PGMV(1,1,YT0%MVL)&
     & ,PGMV(1,1,YT0%MDIV),PGMV(1,1,YT0%MVOR) &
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

  ENDIF

!*     3.1.5 COMPUTE QUANTITIES FOR NH MODEL.

  IF (LNHDYN) THEN

    DO JLEV=1,NFLEVG
      IF (NPDVAR==0) THEN
        ZNHPPI0(KST:KEND) = _ONE_+PGMV(KST:KEND,JLEV,YT0%MSPD)*SITLAF(JLEV) &
         &/PRE0F(KST:KEND,JLEV)
      ELSEIF (NPDVAR==1) THEN
        ZNHPPI0(KST:KEND) = _ONE_+PGMV(KST:KEND,JLEV,YT0%MSPD)
      ELSEIF (NPDVAR==2) THEN
        ZNHPPI0(KST:KEND) = EXP(PGMV(KST:KEND,JLEV,YT0%MSPD))
      ENDIF
      PRRED0(KST:KEND,JLEV) = PR0(KST:KEND,JLEV)/ZNHPPI0(KST:KEND)
      PRTR0(KST:KEND,JLEV) = PRRED0(KST:KEND,JLEV)*PGMV(KST:KEND,JLEV,YT0%MT)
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
   &,PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV)&
   &,PGMV(1,1,YT0%MDIV),PGMV(1,1,YT0%MEDOT),LRUBC &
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
   &PR0,PGMV(1,1,YT0%MT),PGMV(1,1,YT0%MTL),PGMV(1,1,YT0%MTM),&
   &PGFL(1,1,YQ%MPL),PGFL(1,1,YQ%MPM),&
   &ZRT0,PRT0L,PRT0M,'GPRT')

!*     3.1.8 COMPUTES THE GEOPOTENTIAL HEIGHT "gz" AND ITS GRADIENT.

! * "gz" on layers and interlayers.

  PHI0(KST:KEND,NFLEVG)=POROG(KST:KEND)

  IF(LNHDYN) THEN
    CALL GPGEO(NPROMA,KST,KEND,NFLEVG,PHI0,PHIF0,PGMV(1,1,YT0%MT),&
     &PRRED0,PLNPR0,PALPH0)
  ELSE
    CALL GPGEO(NPROMA,KST,KEND,NFLEVG,PHI0,PHIF0,PGMV(1,1,YT0%MT),&
     &PR0,PLNPR0,PALPH0)
  ENDIF

! * "rssavnabla gz" on layers and interlayers.

  IF (.NOT.LNHDYN) THEN
! To be used later also for non hydrostatic model; currently coded and called
! for hydrostatic model only. For NH model there is probably a subset of the
! "gpgrgeo" code in "gnhgrp" with storage in (ZGPHL,ZGPHM) => to be merged
! later. For hyd model, output is needed in "cpdyddh".
    CALL GPGRGEO(LNHDYN &
     & ,NPROMA,KST,KEND,NFLEVG &
     & ,ZPREHYDSPRE0,PGMV(1,1,YT0%MT),PR0,PRT0L,PRT0M,PRE0L,PRE0M &
     & ,PLNPR0,ZLNPR0L,ZLNPR0M,PALPH0,ZALPH0L,ZALPH0M &
     & ,PRTGR0,ZNHPRE0L,ZNHPRE0M &
     & ,POROGL,POROGM &
     & ,PHI0FL,PHI0FM,ZPHI0HL,ZPHI0HM &
     & ,'GPGRGEO')
  ENDIF

!*     3.1.9 COMPUTES KINETIC ENERGY.

  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      PKENE0(JROF,JLEV)=_HALF_* &
       & (PGMV(JROF,JLEV,YT0%MU)**2+PGMV(JROF,JLEV,YT0%MV)**2)
    ENDDO
  ENDDO

!*     3.1.10 COMPUTES HALF-LEVEL WINDS FOR NH MODEL.

  IF(LNHDYN) THEN
    CALL GPHLWI(NPROMA,KST,KEND,PLNPR0,PALPH0,PWW0,'GPHLWI')

    CALL GPHLUV(NPROMA,KST,KEND,PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV)&
     &,PLHU0,PLHV0,PWW0 &
     &,POROGL,POROGM,POROGLL,POROGMM,POROGLM &
     &,PGMV(1,1,YT0%MVOR),PGMV(1,1,YT0%MDIV)&
     &,PGMV(1,1,YT0%MUL),PGMV(1,1,YT0%MVL) &
     &,PALPH0,PGMV(1,1,YT0%MT),PRRED0,'GPHLUV')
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

  IF(LNHDYN) THEN

    CALL GNHGRP(NPROMA,KST,KEND,NFLEVG,VC,VBH &
     &,PRTR0,PRT0L,PRT0M,PRE0L,PRE0M &
     &,ZRPP0,PLNPR0,PALPH0,PRE0,POROGL,POROGM &
     &,PRE0F,POROGLL,POROGMM,POROGLM &
     &,PGMV(1,1,YT0%MSPDL),PGMV(1,1,YT0%MSPDM) &
     &,PGMV(1,1,YT0%MVOR),PGMV(1,1,YT0%MDIV)&
     &,PGMV(1,1,YT0%MSVD),PGMV(1,1,YT0%MSVDL),PGMV(1,1,YT0%MSVDM) &
     &,PGMV(1,1,YAUX%MSVDAUX),PGMV(1,1,YAUX%MSVDAUXL),PGMV(1,1,YAUX%MSVDAUXM) &
     &,PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MUL)&
     &,PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MVL),PGMV(1,1,YT0%MSPD) &
     &,PRDELP0,PGMV(1,1,YT0%MT),PGMV(1,1,YT0%MTL),PGMV(1,1,YT0%MTM),PRTGR0 &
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
    CALL GPRCP(NPROMA,KST,KEND,NFLEVG,&
     &PGFL(1,1,YQ%MP9),PGFL(1,1,YI%MP9),PGFL(1,1,YL%MP9),&
     &PCP9,PR9,ZKAP9)
  ENDIF

!*     3.2.4 COMPUTE QUANTITIES NECESSARY FOR OPTION LVERCOR=.T..

  IF(LVERCOR)THEN
    IF (LSLAG.AND.LADVFW) THEN
      CALL GPVCRS(NPROMVC,KST,KEND,NFLEVG &
       & ,PRE9F,PRE9,PVCRSSA9F,ZVCRSSA9H,PGMV(1,1,YT9%MVCASRS),ZVCASRS9H &
       & ,'GPVCRS')
    ENDIF
  ELSE
    IF (LSLAG) THEN
      PVCRSSA9F(1:NPROMVC,1:NFLEVG)=_ONE_
      ZVCRSSA9H(1:NPROMVC,0:NFLEVG)=_ONE_
      ZVCASRS9H(1:NPROMVC,0:NFLEVG)=_ONE_
    ENDIF
  ENDIF

!*     3.2.5 COMPUTE QUANTITIES FOR NH MODEL.

  IF((LDLDIAB.OR.LSIMPH)) THEN
    IF (LNHDYN) THEN
      DO JLEV=1,NFLEVG
  
        IF (NPDVAR==0) THEN
          ZNHPPI9(KST:KEND) = _ONE_+PGMV(KST:KEND,JLEV,YT9%MSPD)*SITLAF(JLEV) &
           &/PRE9F(KST:KEND,JLEV)
        ELSEIF (NPDVAR==1) THEN
          ZNHPPI9(KST:KEND) = _ONE_+PGMV(KST:KEND,JLEV,YT9%MSPD)
        ELSEIF (NPDVAR==2) THEN
          ZNHPPI9(KST:KEND) = EXP(PGMV(KST:KEND,JLEV,YT9%MSPD))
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
      CALL GPGEO(NPROMA,KST,KEND,NFLEVG,PHI9,PHIF9,&
       &PGMV(1,1,YT9%MT),ZRRED9,PLNPR9,PALPH9)
    ELSE
      CALL GPGEO(NPROMA,KST,KEND,NFLEVG,PHI9,PHIF9,&
       &PGMV(1,1,YT9%MT),PR9,PLNPR9,PALPH9)
    ENDIF
  ENDIF

!*     3.2.10 COMPUTES HALF-LEVEL WINDS FOR NH MODEL.

  IF(LNHDYN) THEN
    CALL GPHLUV(NPROMA,KST,KEND,PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV)&
     &,PLHU9,PLHV9,PWW0 &
     &,POROGL,POROGM,POROGLL,POROGMM,POROGLM &
     &,PGMV(1,1,YT9%MVOR),PGMV(1,1,YT9%MDIV)&
     &,PGMV(1,1,YT9%MUL),PGMV(1,1,YT9%MVL) &
     &,PALPH9,PGMV(1,1,YT9%MT),ZRRED9,'GPHLUV')
  ENDIF

ENDIF


!     ------------------------------------------------------------------

!
!*       4.    INITIALISE AUXILIARY VARIABLES FOR CASE LDLNHSITER=.T.
!              ------------------------------------------------------

IF (LDLNHSITER.AND.(LNHDYN.AND.LPC_OLD)) THEN

  CALL GPHLUV(NPROMA,KST,KEND,PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV)&
   &,PLHU0,PLHV0,PGPNH(1,KGPNWW) &
   &,POROGL,POROGM,POROGLL,POROGMM,POROGLM &
   &,PGMV(1,1,YT0%MVOR),PGMV(1,1,YT0%MDIV)&
   &,PGMV(1,1,YT0%MUL),PGMV(1,1,YT0%MVL) &
   &,PALPH0,PGMV(1,1,YT0%MT),PGPNH(1,KGPNRR),'GPHLUV')

ENDIF

!     ------------------------------------------------------------------

!
!*       5.    TIME DIMENSION (CASE LDLNHSITER=.F. ONLY).
!              ------------------------------------------

IF (.NOT.(LDLNHSITER.AND.LPC_OLD)) THEN
  CALL GPINISLB(&
   ! --- INPUT ---------------------------------------------------------
   & CDCONF,KST,KEND,PTE, &
   & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),PGFL, &
   & PGMV(1,1,YT0%MSPD),PGMV(1,1,YT0%MSVD),PGMV(1,1,YAUX%MSVDAUX),PZSPT0, &
   & PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),PGMV(1,1,YT9%MT), &
   & PGMV(1,1,YT9%MSPD),PGMV(1,1,YT9%MSVD),PGMV(1,1,YT9%MSVDAUX),PZSPT9,& 
   & ZRT0,PVVEL0,PRE0F, &
   ! --- OUTPUT --------------------------------------------------------
   & PGMVT1(1,1,YT1%MU),PGMVT1(1,1,YT1%MV),PGMVT1(1,1,YT1%MT),PGFLT1, &
   & PGMVT1(1,1,YT1%MSPD),PGMVT1(1,1,YT1%MSVD),PB2AUX(1,MSLB2VDAUX1), &
   & PGMVT1S(1,YT1%MSP), &
   & PB2(1,MSLB2VVEL),PQICE,PQLI, &
   ! --- INPUT-TEST ----------------------------------------------------
   & 'GPINISLB')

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
    &PGMV(1,1,YT0%MSPD),PGMV(1,1,YT9%MSVD),PGMV(1,1,YT9%MVOR),&
    &PGMV(1,1,YT9%MDIV),PGMV(1,1,YT9%MUL),PGMV(1,1,YT9%MVL),&
    &PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),PGMV(1,1,YT9%MT),&
    &PGMVS(1,YT9%MSP))
ENDIF

!     ------------------------------------------------------------------

END SUBROUTINE CPG_GP
