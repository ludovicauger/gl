SUBROUTINE CPG_DIA( &
!---------------------------------------------------------------------
! - INPUT .
 & CDCONF, &
 & KST,KEND,KSTC,KENDC,KPCT,KSTGLO,KPROC, &
 & KDDHI, &
 & LDLNHSITER,LDFULLIMP,LDLDIAB,LDLADNMI,LDLFSTEP,LDLRESET, &
 & PGM,PGEMU,PGSQM2,PGELAM,PGNORDL,PGNORDM,PRCORI,PRCORIC,PRATATX,PRATATH, &
 & POROGL,POROGM, &
 & PUT0,PVT0,PTT0,PQT0,PAT0,PSVT0, &
 & PDIVT0,PVORT0,PUT0L,PVT0L,PTT0L,PTT0M,PQT0L,PQT0M, &
 & PLT0L,PLT0M,PIT0L,PIT0M, &
 & PRE0,PRE0F,PDELP0,PRDELP0,PLNPR0,PRTGR0, &
 & PHI0,PHIF0,PHI0FL,PHI0FM,PCP0,PR0, &
 & PEVEL0,PVVEL0,POMEGA,PKENE0, &
 & PSDIV0,PDIVP0,PRT0L,PRT0M,PRE0L,PRE0M, &
 & PSGRTL,PSGRTM, &
 & PVCRSSA0F,PVCRSSA0FL,PVCRSSA0FM,PVCRSSA0H, &
 & PVCASRS0F,PVCASRS0H,PVCW0F,PVCMUS0F, &
 & PITM,PSNS,PTP,PTSOL, &
 & PWP,PWS, &
 & PDHSF, &
 & PCAPE,PCLCC,PCLCH,PCLCL,PCLCM,PCLCT,PCLPH,PCT, &
 & PDIFCQ,PDIFCQN,PDIFCQL,PDIFCS,PDIFTQ,PDIFTQN,PDIFTQL,PDIFTS, &
 & PFCCQL,PFCCQN,PFCHSP,PFCLL,PFCLN,PFCQNNG,PFCQLNG,PFCQNG,PFCS, &
 & PFCSQL,PFCSQN,PFEVL,PFEVN,PFEVV,PFGEL,PFGELS,PFLWSP,PFONTE, &
 & PFPLCL,PFPLCN,PFPLSL,PFPLSN,PFRMH,PFRSO,PFRSOC,PFRSODS,PFRSOLU, &
 & PFRSOPS,PFRSOPT,PFRTH,PFRTHC,PFRTHDS,PFTR,PNEB, &
 & PQICE,PQLI,PQS, &
 & PRH,PRHCLS,PRUISL,PRUISP,PRUISS, &
 & PSTRCU,PSTRCV,PSTRDU,PSTRDV,PSTRTU,PSTRTV, &
 & PUCLS,PVCLS,PTCLS,PQCLS,PUGST,PVGST, &
 & PMOCON,PFDIS, &
 & PFHPCL,PFHPCN,PFHPSL,PFHPSN,PFHSCL,PFHSCN,PFHSSL,PFHSSN, &
!---------------------------------------------------------------------
! - INPUT/OUTPUT .
 & PDHCV, &
!---------------------------------------------------------------------
! - INPUT-TEST .
 & CDLOCK)

#include "tsmbkind.h"

USE YOEPHY   , ONLY : LEPHYS   ,LAGPHY
USE YOMCT0   , ONLY : LVERCOR  ,NFRCO, LPC_FULL
USE YOMCT3   , ONLY : NSTEP
USE YOMDIM   , ONLY : NFLEVG   ,NFPASS   ,NPROMA   ,&
            &NPROMM   ,NPROMNH  ,LGPA     ,NPROMVC
USE YOMLDDH  , ONLY : LSDDH
USE YOMINI   , ONLY : LINITER
USE YOMMDDH  , ONLY : NDHCSSU  ,NDHCVSUN
USE YOMPHY   , ONLY : LMPHYS
USE YOMSIMPHL, ONLY : LSIMPH   ,LTRAJPS
USE YOMCFU   , ONLY : LCUMFU
USE YOMPPC   , ONLY : LMOVPH
USE YOMDPHY  , ONLY : NTSSG    ,NCSS
USE YOMXFU   , ONLY : LXFU

#ifdef DOC
!**** *CPG_DIA* - Grid point calculations: diagnostics.

!     Purpose.
!     --------
!           Grid point calculations: diagnostics using non lagged dynamics
!           and non lagged physics (DDH, CFU, XFU).

!**   Interface.
!     ----------
!        *CALL* *CPG_DIA(...)*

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
!        KPROC     : packet number.
!        KDDHI     : internal domain to which each point belongs (DDH).
!        LDLNHSITER: .T.: NH iteration after Bubnova et al. (1995).
!        LDFULLIMP : .T.: predictor-corrector timestepping activated.
!        LDLDIAB   : .T. if complete physics is activated.
!        LDLADNMI  : .T. if adiabatic NNMI iteration.
!        LDLFSTEP  : .T. if first step.
!        LDLRESET  : ??? (used in CPXFU).
!        PGM       : mapping factor.
!        PGEMU     : sinus of the grid-point geographical latitude.
!        PGSQM2    : cosine of the grid-point geographical latitude.
!        PGELAM    : grid-point geographical longitude.
!        PGNORDL   : zonal component ("Gnordl") of the unit vector
!                    directed towards the true North pole.
!        PGNORDM   : meridian component ("Gnordm") of the unit vector
!                    directed towards the true North pole.
!        PRCORI    : Coriolis parameter "f = 2 Omega sin(theta)".
!        PRCORIC   : 2 Omega cos(theta).
!        PRATATX   : spherical geometry: zero
!                    plane geometry: 2 S (sin(theta) - K_L)/(a cos(theta))
!                    Used for curvature terms.
!        PRATATH   : spherical geometry: 2 tan(theta_bne)/a
!                    (theta_bne = tilted but not stretched sphere latitude)
!                    plane geometry: 2 C (sin(theta) - K_L)/(a cos(theta))
!                    Used for curvature terms.
!        POROGL    : zonal component of "rssavnabla(surf orography)"
!        POROGM    : meridian component of "rssavnabla(surf orography)"
!        PUT0      : zonal wind time t on layers.
!        PVT0      : meridian wind time t on layers.
!        PTT0      : temperature "T" at time t.
!        PQT0      : humidity "q" at t.
!        PAT0      : cloud fraction "qa" at t.
!        PSVT0     : passive scalars at t.
!        PDIVT0    : divergence at t.
!        PVORT0    : vorticity at t.
!        PUT0L     : zonal component of "rssavnabla U-wind" at t.
!        PVT0L     : zonal component of "rssavnabla V-wind" at t.
!        PTT0L     : zonal component of "rssavnabla T" at t.
!        PTT0M     : meridian component of "rssavnabla T" at t.
!        PQT0L     : zonal component of "rssavnabla q" at t.
!        PQT0M     : meridian component of "rssavnabla q" at t.
!        PLT0L     : zonal component of "rssavnabla ql" at t.
!        PLT0M     : meridian component of "rssavnabla ql" at t.
!        PIT0L     : zonal component of "rssavnabla qi" at t.
!        PIT0M     : meridian component of "rssavnabla qi" at t.
!        PRE0      : hydrostatic pressure "prehyd" on interlayers at time t.
!        PRE0F     : hydrostatic pressure "prehyd" on layers at time t.
!        PDELP0    : hydrostatic pressure depth of layers at t.
!        PRDELP0   : 1/(hydrostatic pressure depth of layers) at t.
!        PLNPR0    : "delta" on layers at time t.
!        PRTGR0    : scalar ratio of vectors "(rssavnabla prehyd)/prehyd"
!        PHI0      : geopotential height "gz" at t on interlayers.
!        PHIF0     : geopotential height "gz" at t on layers.
!        PHI0FL    : zonal component of "rssavnabla (gz)" on layers.
!        PHI0FM    : meridian component of "rssavnabla (gz)" on layers.
!        PCP0      : "cp" at t.
!        PR0       : air constant "R" at t.
!        PEVEL0    : "etadot d prehyd / d eta" at t.
!                    On interlayers (resp. layers) if LVERTFE=F (resp. T).
!        PVVEL0    : "omega/prehyd" on layers at t.
!        POMEGA    : "omega" on layers at t, including the "lrubc" and
!                    "delta m=1" effects.
!        PKENE0    : kinetic energy at t.
!        PSDIV0    : vertical integral of divergence without
!                    "lrubc" and "delta m=1" contributions.
!        PDIVP0    : "rssavnabla( (rs/a) * vec(V) * (Delta prehyd) )" on layers.
!        PRT0L     : zonal component of "rssavnabla RT" on layers.
!        PRT0M     : meridian component of "rssavnabla RT" on layers.
!        PRE0L     : zonal component of "rssavnabla prehyds" on layers.
!        PRE0M     : meridian component of "rssavnabla prehyds" on layers.
!        PSGRTL    : semi-reduced zonal component of the pressure force grad.
!        PSGRTM    : semi-reduced merid. component of the pressure force grad.
!        PVCRSSA0F : "rs/a" on layers at t.
!        PVCRSSA0FL: zonal comp. of "rssavnabla rs/a" on layers at t.
!        PVCRSSA0FM: meridian comp. of "rssavnabla rs/a" on layers at t.
!        PVCRSSA0H : "rs/a" on interlayers at t.
!        PVCASRS0F : "a/rs" on layers at t.
!        PVCASRS0H : "a/rs" on interlayers at t.
!        PVCW0F    : pseudo-vertical velocity " W = Drs/Dt " on layers at t.
!        PVCMUS0F  : "mu_s" on layers at t.
!        PITM      : land-sea mask.
!        PSNS      : mass of snow per unit surface.
!        PTP       : deep layer temperature.
!        PTSOL     : surface temperature.
!        PWP       : deep layer water content.
!        PWS       : surface layer water content.
!        PDHSF     : distribution of horizontal mean weights used for
!                    simplified radiation scheme.
!        ---------------------- output of aplpar ------------------------------
!        PCAPE     : CAPE.
!        PCLCC     : convective cloud cover (diagnostic).
!        PCLCH     : high cloud cover (diagnostic).
!        PCLCL     : low cloud cover (diagnostic).
!        PCLCM     : medium cloud cover (diagnostic).
!        PCLCT     : total cloud cover (diagnostic).
!        PCLPH     : height (in meters) of the PBL.
!        PCT       : thermical coefficient of soil-vegetation middle.
!        PDIFCQ    : convective flux of specific humidity (not rain/snow).
!        PDIFCQN   : convective flux of solid water (not rain/snow).
!        PDIFCQL   : convective flux of liquid water (not rain/snow).
!        PDIFCS    : convective flux of enthalpy (not rain/snow).
!        PDIFTQ    : turbulent flux (inc. "q" negative) of specific humidity.
!        PDIFTQN   : turbulent flux (inc. "q" negative) of solid water.
!        PDIFTQL   : turbulent flux (inc. "q" negative) of liquid water.
!        PDIFTS    : turbulent flux of enthalpy (or dry static energy).
!        PFCCQL    : convective condensation flux for liquid water.
!        PFCCQN    : convective condensation flux for ice.
!        PFCHSP    : heat flux from surface to deep soil.
!        PFCLL     : latent heat flux over liquid water (or wet soil).
!        PFCLN     : latent heat flux over snow (or ice).
!        PFCQNNG   : pseudo-flux of ice to correct for "qi"<0.
!        PFCQLNG   : pseudo-flux of liquid water to correct for "ql"<0.
!        PFCQNG    : pseudo-flux of water to correct for Q<0.
!        PFCS      : sensible heat flux at surface level.
!        PFCSQL    : stratiform condensation flux for liquid water.
!        PFCSQN    : stratiform condensation flux for ice.
!        PFEVL     : water vapour flux over liquid water (or wet soil).
!        PFEVN     : water vapour flux over snow (or ice) and frozen soil.
!        PFEVV     : evapotranspiration flux.
!        PFGEL     : freezing flux of soil water.
!        PFGELS    : freezing flux of soil water at surface level.
!        PFLWSP    : water flux from surface to deep soil.
!        PFONTE    : water flux corresponding to surface snow melt.
!        PFPLCL    : convective precipitation as rain.
!        PFPLCN    : convective precipitation as snow.
!        PFPLSL    : stratiform precipitation as rain.
!        PFPLSN    : stratiform precipitation as snow.
!        PFRMH     : mesospheric enthalpy flux.
!        PFRSO     : shortwave radiative flux.
!        PFRSOC    : shortwave clear sky radiative flux.
!        PFRSODS   : surface downwards diff. solar flux.
!        PFRSOLU   : downward lunar flux at surface.
!        PFRSOPS   : surface parallel solar flux.
!        PFRSOPT   : top parallel solar flux.
!        PFRTH     : longwave radiative flux.
!        PFRTHC    : longwave clear sky radiative flux.
!        PFRTHDS   : surface downwards IR flux.
!        PFTR      : transpiration flux.
!        PNEB      : fractional cloudiness for radiation.
!        PQICE     : specific humidity of solid water for radiation.
!        PQLI      : specific humidity of liquid water for radiation.
!        PQS       : specific humidity at surface level.
!        PRH       : relative humidity.
!        PRHCLS    : relative humidity at 2 meters (diagnostic).
!        PRUISL    : run-off flux out the interception water-tank.
!        PRUISP    : run-off flux in soil.
!        PRUISS    : run-off flux at surface level.
!        PSTRCU    : convective flux of momentum "U".
!        PSTRCV    : convective flux of momentum "V".
!        PSTRDU    : gravity wave drag flux "U".
!        PSTRDV    : gravity wave drag flux "V".
!        PSTRTU    : turbulent flux of momentum "U".
!        PSTRTV    : turbulent flux of momentum "V".
!        PUCLS     : U-component of wind at 10 meters (diagnostic).
!        PVCLS     : V-component of wind at 10 meters (diagnostic).
!        PTCLS     : temperature at 2 meters (diagnostic).
!        PQCLS     : specific humidity at 2 meters (diagnostic).
!        PUGST     : U-component of gusts (diagnostic).
!        PVGST     : V-component of gusts (diagnostic).
!        ---------------------- end of output of aplpar -----------------------
!        PMOCON    : moisture convergence.
!        PFDIS     : enthalpy flux due to dissipation of kinetic energy. 
!        PFHPCL    : liquid water convective condensation enthalpy flux.
!        PFHPCN    : snow convective condensation enthalpy flux.
!        PFHPSL    : liquid water stratiform condensation enthalpy flux.
!        PFHPSN    : snow stratiform condensation enthalpy flux.
!        PFHSCL    : sensible heat flux due to liquid convective precipitations.
!        PFHSCN    : sensible heat flux due to snow convective precipitations.
!        PFHSSL    : sensible heat flux due to liquid stratiform precipitations.
!        PFHSSN    : sensible heat flux due to snow stratiform precipitations.
!

!     INPUT/OUTPUT:
!     -------------
!        PDHCV     : result array containing flux divergences and fluxes.
!                    Entering this routine this array is assumed to be
!                    pre-initialised with zeros.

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
!        ARPEGE documentation about Eulerian and semi-Lagrangian schemes.

!     Author.
!     -------
!        K. YESSAD after part 8 of CPG. 

!     Modifications.
!     --------------
!      Original : 2001-08-13
!      04 JAN 2002: K.YESSAD - pruning; thin layer hyp relaxation for SL.
!      Modified 03-2002  J.Vivoda : PC schemes for NH dynamics (LPC_XXXX keys)
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * INPUT:
CHARACTER*1,INTENT(IN):: CDCONF
INTEGER_M,INTENT(IN)  :: KST
INTEGER_M,INTENT(IN)  :: KEND
INTEGER_M,INTENT(IN)  :: KSTC
INTEGER_M,INTENT(IN)  :: KENDC
INTEGER_M,INTENT(IN)  :: KPCT
INTEGER_M,INTENT(IN)  :: KSTGLO
INTEGER_M,INTENT(IN)  :: KPROC
INTEGER_M,INTENT(IN)  :: KDDHI(NPROMA)
LOGICAL,INTENT(IN)    :: LDLNHSITER
LOGICAL,INTENT(IN)    :: LDFULLIMP
LOGICAL,INTENT(IN)    :: LDLDIAB
LOGICAL,INTENT(IN)    :: LDLADNMI
LOGICAL,INTENT(IN)    :: LDLFSTEP
LOGICAL,INTENT(IN)    :: LDLRESET
! * geographical quantities.
REAL_B,INTENT(IN)     :: PGM(NPROMA)
REAL_B,INTENT(IN)     :: PGEMU(NPROMA)
REAL_B,INTENT(IN)     :: PGSQM2(NPROMA)
REAL_B,INTENT(IN)     :: PGELAM(NPROMA)
REAL_B,INTENT(IN)     :: PGNORDL(NPROMA)
REAL_B,INTENT(IN)     :: PGNORDM(NPROMA)
REAL_B,INTENT(IN)     :: PRCORI(NPROMA)
REAL_B,INTENT(IN)     :: PRCORIC(NPROMA)
REAL_B,INTENT(IN)     :: PRATATX(NPROMA)
REAL_B,INTENT(IN)     :: PRATATH(NPROMA)
REAL_B,INTENT(IN)     :: POROGL(NPROMA)
REAL_B,INTENT(IN)     :: POROGM(NPROMA)
! * t quantities.
REAL_B,INTENT(IN)     :: PUT0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PVT0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PTT0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PQT0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PAT0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PSVT0(NPROMA,NFLEVG,NFPASS)
REAL_B,INTENT(IN)     :: PDIVT0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PVORT0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PUT0L(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PVT0L(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PTT0L(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PTT0M(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PQT0L(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PQT0M(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PLT0L(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PLT0M(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PIT0L(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PIT0M(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PRE0(NPROMA,0:NFLEVG)
REAL_B,INTENT(IN)     :: PRE0F(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PDELP0(NPROMA,0:NFLEVG+1)
REAL_B,INTENT(IN)     :: PRDELP0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PLNPR0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PRTGR0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PHI0(NPROMA,0:NFLEVG)
REAL_B,INTENT(IN)     :: PHIF0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PHI0FL(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PHI0FM(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PCP0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PR0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PEVEL0(NPROMA,0:NFLEVG)
REAL_B,INTENT(IN)     :: PVVEL0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: POMEGA(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PKENE0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PSDIV0(NPROMA,0:NFLEVG)
REAL_B,INTENT(IN)     :: PDIVP0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PRT0L(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PRT0M(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PRE0L(NPROMA)
REAL_B,INTENT(IN)     :: PRE0M(NPROMA)
REAL_B,INTENT(IN)     :: PSGRTL(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PSGRTM(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PVCRSSA0F(NPROMVC,NFLEVG)
REAL_B,INTENT(IN)     :: PVCRSSA0FL(NPROMVC,NFLEVG)
REAL_B,INTENT(IN)     :: PVCRSSA0FM(NPROMVC,NFLEVG)
REAL_B,INTENT(IN)     :: PVCRSSA0H(NPROMVC,0:NFLEVG)
REAL_B,INTENT(IN)     :: PVCASRS0F(NPROMVC,NFLEVG)
REAL_B,INTENT(IN)     :: PVCASRS0H(NPROMVC,0:NFLEVG)
REAL_B,INTENT(IN)     :: PVCW0F(NPROMVC,NFLEVG)
REAL_B,INTENT(IN)     :: PVCMUS0F(NPROMVC,NFLEVG)
! * surface quantities.
REAL_B,INTENT(IN)     :: PITM(NPROMA)
REAL_B,INTENT(IN)     :: PSNS(NPROMA)
REAL_B,INTENT(IN)     :: PTP(NPROMA)
REAL_B,INTENT(IN)     :: PTSOL(NPROMA)
REAL_B,INTENT(IN)     :: PWP(NPROMA)
REAL_B,INTENT(IN)     :: PWS(NPROMA)
REAL_B,INTENT(IN)     :: PDHSF(NPROMA)
! * output of aplpar.
REAL_B,INTENT(IN)     :: PCAPE(NPROMM)
REAL_B,INTENT(IN)     :: PCLCC(NPROMM)
REAL_B,INTENT(IN)     :: PCLCH(NPROMM)
REAL_B,INTENT(IN)     :: PCLCL(NPROMM)
REAL_B,INTENT(IN)     :: PCLCM(NPROMM)
REAL_B,INTENT(IN)     :: PCLCT(NPROMA)
REAL_B,INTENT(IN)     :: PCLPH(NPROMM)
REAL_B,INTENT(IN)     :: PCT(NPROMM)
REAL_B,INTENT(IN)     :: PDIFCQ(NPROMM,0:NFLEVG)
REAL_B,INTENT(IN)     :: PDIFCQN(NPROMM,0:NFLEVG)
REAL_B,INTENT(IN)     :: PDIFCQL(NPROMM,0:NFLEVG)
REAL_B,INTENT(IN)     :: PDIFCS(NPROMM,0:NFLEVG)
REAL_B,INTENT(IN)     :: PDIFTQ(NPROMM,0:NFLEVG)
REAL_B,INTENT(IN)     :: PDIFTQN(NPROMM,0:NFLEVG)
REAL_B,INTENT(IN)     :: PDIFTQL(NPROMM,0:NFLEVG)
REAL_B,INTENT(IN)     :: PDIFTS(NPROMM,0:NFLEVG)
REAL_B,INTENT(IN)     :: PFCCQL(NPROMM,0:NFLEVG)
REAL_B,INTENT(IN)     :: PFCCQN(NPROMM,0:NFLEVG)
REAL_B,INTENT(IN)     :: PFCHSP(NPROMM,NCSS)
REAL_B,INTENT(IN)     :: PFCLL(NPROMM,NTSSG+1)
REAL_B,INTENT(IN)     :: PFCLN(NPROMM,NTSSG+1)
REAL_B,INTENT(IN)     :: PFCQNNG(NPROMM,0:NFLEVG)
REAL_B,INTENT(IN)     :: PFCQLNG(NPROMM,0:NFLEVG)
REAL_B,INTENT(IN)     :: PFCQNG(NPROMM,0:NFLEVG)
REAL_B,INTENT(IN)     :: PFCS(NPROMM,NTSSG+1)
REAL_B,INTENT(IN)     :: PFCSQL(NPROMM,0:NFLEVG)
REAL_B,INTENT(IN)     :: PFCSQN(NPROMM,0:NFLEVG)
REAL_B,INTENT(IN)     :: PFEVL(NPROMM,NTSSG+1)
REAL_B,INTENT(IN)     :: PFEVN(NPROMM,NTSSG+1)
REAL_B,INTENT(IN)     :: PFEVV(NPROMM)
REAL_B,INTENT(IN)     :: PFGEL(NPROMM)
REAL_B,INTENT(IN)     :: PFGELS(NPROMM)
REAL_B,INTENT(IN)     :: PFLWSP(NPROMM)
REAL_B,INTENT(IN)     :: PFONTE(NPROMM)
REAL_B,INTENT(IN)     :: PFPLCL(NPROMM,0:NFLEVG)
REAL_B,INTENT(IN)     :: PFPLCN(NPROMM,0:NFLEVG)
REAL_B,INTENT(IN)     :: PFPLSL(NPROMM,0:NFLEVG)
REAL_B,INTENT(IN)     :: PFPLSN(NPROMM,0:NFLEVG)
REAL_B,INTENT(IN)     :: PFRMH (NPROMM,0:NFLEVG)
REAL_B,INTENT(IN)     :: PFRSO(NPROMM,0:NFLEVG,NTSSG+1)
REAL_B,INTENT(IN)     :: PFRSOC(NPROMM,0:1)
REAL_B,INTENT(IN)     :: PFRSODS(NPROMM)
REAL_B,INTENT(IN)     :: PFRSOLU(NPROMM)
REAL_B,INTENT(IN)     :: PFRSOPS(NPROMM)
REAL_B,INTENT(IN)     :: PFRSOPT(NPROMM)
REAL_B,INTENT(IN)     :: PFRTH(NPROMM,0:NFLEVG,NTSSG+1)
REAL_B,INTENT(IN)     :: PFRTHC(NPROMM,0:1)
REAL_B,INTENT(IN)     :: PFRTHDS(NPROMM)
REAL_B,INTENT(IN)     :: PFTR(NPROMM)
REAL_B,INTENT(IN)     :: PNEB(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PQICE(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PQLI(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PQS(NPROMA)
REAL_B,INTENT(IN)     :: PRH(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PRHCLS(NPROMM)
REAL_B,INTENT(IN)     :: PRUISL(NPROMM)
REAL_B,INTENT(IN)     :: PRUISP(NPROMM)
REAL_B,INTENT(IN)     :: PRUISS(NPROMM)
REAL_B,INTENT(IN)     :: PSTRCU(NPROMM,0:NFLEVG)
REAL_B,INTENT(IN)     :: PSTRCV(NPROMM,0:NFLEVG)
REAL_B,INTENT(IN)     :: PSTRDU(NPROMM,0:NFLEVG)
REAL_B,INTENT(IN)     :: PSTRDV(NPROMM,0:NFLEVG)
REAL_B,INTENT(IN)     :: PSTRTU(NPROMM,0:NFLEVG)
REAL_B,INTENT(IN)     :: PSTRTV(NPROMM,0:NFLEVG)
REAL_B,INTENT(IN)     :: PUCLS(NPROMM)
REAL_B,INTENT(IN)     :: PVCLS(NPROMM)
REAL_B,INTENT(IN)     :: PTCLS(NPROMM)
REAL_B,INTENT(IN)     :: PQCLS(NPROMM)
REAL_B,INTENT(IN)     :: PUGST(NPROMM)
REAL_B,INTENT(IN)     :: PVGST(NPROMM)
! * other physical quantities.
REAL_B,INTENT(IN)     :: PMOCON(NPROMM)
REAL_B,INTENT(IN)     :: PFDIS(NPROMM,0:NFLEVG)
REAL_B,INTENT(IN)     :: PFHPCL(NPROMM,0:NFLEVG)
REAL_B,INTENT(IN)     :: PFHPCN(NPROMM,0:NFLEVG)
REAL_B,INTENT(IN)     :: PFHPSL(NPROMM,0:NFLEVG)
REAL_B,INTENT(IN)     :: PFHPSN(NPROMM,0:NFLEVG)
REAL_B,INTENT(IN)     :: PFHSCL(NPROMM,0:NFLEVG)
REAL_B,INTENT(IN)     :: PFHSCN(NPROMM,0:NFLEVG)
REAL_B,INTENT(IN)     :: PFHSSL(NPROMM,0:NFLEVG)
REAL_B,INTENT(IN)     :: PFHSSN(NPROMM,0:NFLEVG)

! * INPUT/OUTPUT:
REAL_B,INTENT(INOUT)  :: PDHCV(NPROMA,0:NFLEVG,NDHCVSUN)

! * INPUT-TEST:
CHARACTER*7,INTENT(IN):: CDLOCK

!     ------------------------------------------------------------------

! * LOCAL INTEGER SCALARS:
INTEGER_M :: ILEVCO, JLEV

! * LOCAL LOGICAL SCALARS:
LOGICAL :: LLDYN, LLPHY, LLUSE_STR, LLUSE_CLSGST

! * LOCAL REAL ARRAYS:
REAL_B :: ZDHCS(NPROMM,NDHCSSU)
REAL_B :: ZDUM1(NPROMA)
REAL_B :: ZENTRA(NPROMA,NFLEVG)
REAL_B :: ZENTRV(NPROMA,NFLEVG)
REAL_B :: ZNEB(NPROMA,NFLEVG)
REAL_B :: ZQSAT(NPROMA,NFLEVG)
REAL_B :: ZRH(NPROMA,NFLEVG)
REAL_B :: ZSTRCU(NPROMM,0:NFLEVG)
REAL_B :: ZSTRCV(NPROMM,0:NFLEVG)
REAL_B :: ZSTRDU(NPROMM,0:NFLEVG)
REAL_B :: ZSTRDV(NPROMM,0:NFLEVG)
REAL_B :: ZSTRTU(NPROMM,0:NFLEVG)
REAL_B :: ZSTRTV(NPROMM,0:NFLEVG)
REAL_B :: ZUCLS(NPROMM)
REAL_B :: ZUGST(NPROMM)
REAL_B :: ZUZGEO(NPROMA,NFLEVG)
REAL_B :: ZVCLS(NPROMM)
REAL_B :: ZVGST(NPROMM)
REAL_B :: ZVMGEO(NPROMA,NFLEVG)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'CPG_DIA') CALL ABOR1('CPG_DIA: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    DDH:
!              ----

IF(((.NOT.LDFULLIMP).OR.(CDCONF .NE. 'T')).AND..NOT.(LPC_FULL.AND.CDCONF=='S'))THEN
  
  IF ((NSTEP >= 0).AND.LSDDH.AND.(.NOT.LINITER).AND.(CDCONF /= 'X')&
   &.AND.(.NOT.LDLNHSITER)) THEN

    IF(LAGPHY.OR.(.NOT.LDLDIAB)) THEN

      LLPHY=.FALSE.
      CALL GPRH(.FALSE.,NPROMA,KST,KEND,NFLEVG,_ONE_,_ZERO_,&
               &PQT0,PTT0,PRE0F,ZQSAT,ZRH)
  
      ZDUM1(KST:KEND)=_ZERO_
  
      IF(LGPA) THEN
        ZNEB(KST:KEND,1:NFLEVG)=PAT0(KST:KEND,1:NFLEVG)
      ELSE
        ZNEB(KST:KEND,1:NFLEVG)=PNEB(KST:KEND,1:NFLEVG)
      ENDIF
  
      ! * COMP. OF DYNAMICAL VARIABLES AND FLUX/TENDENCIES
  
      CALL CPDYDDH (NPROMA,NPROMVC,KST,KEND,NFLEVG,NFPASS,&
       &LVERCOR,&
       &PVCRSSA0F,PVCRSSA0FL,PVCRSSA0FM,PVCRSSA0H,PVCASRS0F,PVCASRS0H,&
       &PVCW0F,PVCMUS0F,&
       &PGEMU, PGSQM2, PGELAM,&
       &PGNORDL,PGNORDM,PRCORI,PRCORIC,&
       &PRATATH,PRATATX,&
       &PDELP0(1,1),PRDELP0,PR0,PRTGR0,PSGRTL,PSGRTM,&
       &PCP0,PHI0,PHIF0,PHI0FL,PHI0FM,PVVEL0,PSDIV0,&
       &PDIVT0, PDIVP0, PUT0, PVT0, PTT0, PQT0, PKENE0,&
       &PVORT0, PUT0L, PVT0L,&
       &PTT0L, PTT0M, PQT0L, PQT0M,&
       &PRT0L, PRT0M, POROGL, POROGM, PLNPR0,&
       &PRE0L, PRE0M, PRE0F, PRE0,&
       &PEVEL0, POMEGA,&
       &PFPLCL, PFPLCN, PFPLSL, PFPLSN,&
       &ZDUM1, ZDUM1, ZRH, ZNEB,&
       &PQLI,PQICE,PLT0L,PLT0M,PIT0L,PIT0M,PSVT0,&
       &ZUZGEO, ZVMGEO, PDHCV, ZENTRA, ZENTRV,&
       &'CPDYDDH')

    ELSE

      IF(.NOT.(LMPHYS.OR.LEPHYS)) THEN
        LLPHY=.FALSE.
        CALL GPRH(.FALSE.,NPROMA,KST,KEND,NFLEVG,&
         &_ONE_,_ZERO_,PQT0,PTT0,PRE0F,ZQSAT,ZRH)
      ELSE
        ZRH(KST:KEND,1:NFLEVG)=PRH(KST:KEND,1:NFLEVG)
        LLPHY=.TRUE.
      ENDIF

      ! * COMP. OF DYNAMICAL VARIABLES AND FLUX/TENDENCIES

      CALL CPDYDDH (NPROMA,NPROMVC,KST,KEND,NFLEVG,NFPASS,&
       &LVERCOR,&
       &PVCRSSA0F,PVCRSSA0FL,PVCRSSA0FM,PVCRSSA0H,PVCASRS0F,PVCASRS0H,&
       &PVCW0F,PVCMUS0F,&
       &PGEMU, PGSQM2, PGELAM,&
       &PGNORDL,PGNORDM,PRCORI,PRCORIC,&
       &PRATATH,PRATATX,&
       &PDELP0(1,1),PRDELP0,PR0,PRTGR0,PSGRTL,PSGRTM,&
       &PCP0,PHI0,PHIF0,PHI0FL,PHI0FM,PVVEL0,PSDIV0,&
       &PDIVT0, PDIVP0, PUT0, PVT0, PTT0, PQT0, PKENE0,&
       &PVORT0, PUT0L, PVT0L,&
       &PTT0L, PTT0M, PQT0L, PQT0M,&
       &PRT0L, PRT0M, POROGL, POROGM, PLNPR0,&
       &PRE0L, PRE0M, PRE0F, PRE0,&
       &PEVEL0, POMEGA,&
       &PFPLCL, PFPLCN, PFPLSL, PFPLSN,&
       &PQS, PTSOL, ZRH, PNEB,&
       &PQLI,PQICE,PLT0L,PLT0M,PIT0L,PIT0M,PSVT0,&
       &ZUZGEO, ZVMGEO, PDHCV, ZENTRA, ZENTRV,&
       &'CPDYDDH')
  
      ! * COMP. OF PHYS. FIELDS AND SURFACE FLUXES
  
      IF(LMPHYS.OR.LEPHYS) THEN
        CALL CPPHDDH (NPROMA,NPROMVC,KST,KEND,NFLEVG,.TRUE.,&
         &LVERCOR,PVCRSSA0H,&
         &PGNORDL, PGNORDM, ZUZGEO, ZVMGEO,&
         &PGEMU, PGSQM2, PGELAM,&
         &PSNS,PTP,PTSOL,&
         &PWP,PWS,PTT0,PITM,&
         &PDIFCQ, PDIFCS, PDIFTQ, PDIFTS, PFCQNG,&
         &PFPLCL, PFPLCN, PFPLSL, PFPLSN, PFRSO, PFRTH,&
         &PFHPCL, PFHPCN, PFHPSL, PFHPSN,&
         &PSTRCU, PSTRCV, PSTRDU, PSTRDV, PSTRTU, PSTRTV,&
         &PCT,&
         &PFCHSP, PFCLL, PFCLN, PFCS, PFEVL, PFEVN, PFLWSP,&
         &PFONTE, PRUISP, PRUISS,&
         &ZENTRA, ZENTRV,&
         &PDIFTQL,PDIFTQN,PDIFCQL,PDIFCQN,PFCQLNG,PFCQNNG,&
         &PFHSCL,PFHSCN,PFHSSL,PFHSSN,&
         &PFCCQL,PFCCQN,PFCSQL,PFCSQN,&
         &PDHCV,ZDHCS,&
         &'CPPHDDH')
      ENDIF

    ENDIF
  
    ! * STORE/ACCUM. IN HORIZONTAL MEAN ARRAYS
  
    LLDYN=.TRUE.
    CALL CPCUDDH (NPROMA,KST,KEND,KDDHI,PDHSF,PDHCV,ZDHCS,LLDYN,LLPHY)
  
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       2.    CFU AND XFU:
!              ------------

!*    2.1   DIVIDE SOME QUANTITIES LINKED TO (U,V) BY THE MAPPING FACTOR.

! * Search the cases where the arrays ZSTR.. are diagnosed.
!   For these cases, copy PSTR.. into ZSTR.
LLUSE_STR=.FALSE.
IF(((.NOT.LDFULLIMP).OR.(CDCONF .NE. 'T')).AND..NOT.(LPC_FULL.AND.CDCONF.EQ.'S'))THEN
  IF(LCUMFU.AND.(.NOT.LDLNHSITER).AND.(.NOT.LINITER).AND.(CDCONF /= 'X').AND.&
   &(.NOT.LAGPHY))THEN
    ! - use them in the CFU.
    LLUSE_STR=.TRUE.
  ENDIF
  IF((NFRCO /= 0).AND.(CDCONF /= 'X').AND.(.NOT.LAGPHY).AND.(.NOT.LDLNHSITER))&
   &THEN
    ! - use them in the CUMCODM.
    LLUSE_STR=.TRUE.
  ENDIF
  IF (LXFU.AND.LDLDIAB.AND.(.NOT.LINITER).AND.(.NOT.LDLNHSITER)) THEN
    ! - use them in the XFU.
    LLUSE_STR=.TRUE.
  ENDIF
ENDIF
IF (LLUSE_STR) THEN
  DO JLEV=0,NFLEVG
    ZSTRCU(KST:KEND,JLEV)=PSTRCU(KST:KEND,JLEV)
    ZSTRCV(KST:KEND,JLEV)=PSTRCV(KST:KEND,JLEV)
    ZSTRDU(KST:KEND,JLEV)=PSTRDU(KST:KEND,JLEV)
    ZSTRDV(KST:KEND,JLEV)=PSTRDV(KST:KEND,JLEV)
    ZSTRTU(KST:KEND,JLEV)=PSTRTU(KST:KEND,JLEV)
    ZSTRTV(KST:KEND,JLEV)=PSTRTV(KST:KEND,JLEV)
  ENDDO
ENDIF

! * Search the cases where the arrays Z(U,V)CLS and Z(U,V)GST are diagnosed.
!   For these cases, copy P(U,V)CLS and P(U,V)GST into Z(U,V)CLS and Z(U,V)GST.
LLUSE_CLSGST=.FALSE.
IF(((.NOT.LDFULLIMP).OR.(CDCONF .NE. 'T')).AND..NOT.(LPC_FULL.AND.CDCONF.EQ.'S'))THEN
  IF (LXFU.AND.LDLDIAB.AND.(.NOT.LINITER).AND.(.NOT.LDLNHSITER)) THEN
    ! - use them in the XFU.
    LLUSE_CLSGST=.TRUE.
  ENDIF
ENDIF
IF (LLUSE_CLSGST) THEN
  ZUCLS(KST:KEND)=PUCLS(KST:KEND)
  ZVCLS(KST:KEND)=PVCLS(KST:KEND)
  ZUGST(KST:KEND)=PUGST(KST:KEND)
  ZVGST(KST:KEND)=PVGST(KST:KEND)
ENDIF

! * Divide the arrays by the mapping factor for the cases
!   where the quantities to diagnose are the reduced ones.
!!! -- Test to be checked, seems suspicious -- !!!
IF ((.NOT.LDLADNMI).AND.(.NOT.LDLNHSITER).AND.(LDLDIAB.OR.&
     &(LSIMPH.AND.(.NOT.LTRAJPS)))) THEN
  IF (LLUSE_STR) THEN
    DO JLEV=0,NFLEVG
      ZSTRCU(KST:KEND,JLEV)=ZSTRCU(KST:KEND,JLEV)/PGM(KST:KEND)
      ZSTRCV(KST:KEND,JLEV)=ZSTRCV(KST:KEND,JLEV)/PGM(KST:KEND)
      ZSTRDU(KST:KEND,JLEV)=ZSTRDU(KST:KEND,JLEV)/PGM(KST:KEND)
      ZSTRDV(KST:KEND,JLEV)=ZSTRDV(KST:KEND,JLEV)/PGM(KST:KEND)
      ZSTRTU(KST:KEND,JLEV)=ZSTRTU(KST:KEND,JLEV)/PGM(KST:KEND)
      ZSTRTV(KST:KEND,JLEV)=ZSTRTV(KST:KEND,JLEV)/PGM(KST:KEND)
    ENDDO
  ENDIF
  IF (LLUSE_CLSGST) THEN
    ZUCLS(KST:KEND)=ZUCLS(KST:KEND)/PGM(KST:KEND)
    ZVCLS(KST:KEND)=ZVCLS(KST:KEND)/PGM(KST:KEND)
    ZUGST(KST:KEND)=ZUGST(KST:KEND)/PGM(KST:KEND)
    ZVGST(KST:KEND)=ZVGST(KST:KEND)/PGM(KST:KEND)
  ENDIF
ENDIF

IF(((.NOT.LDFULLIMP).OR.(CDCONF .NE. 'T')).AND..NOT.(LPC_FULL.AND.CDCONF.EQ.'S'))THEN

!*    2.2   CUMUL OF FLUX DIAGNOSTICS

  IF(LCUMFU.AND.(.NOT.LDLNHSITER).AND.(.NOT.LINITER).AND.(CDCONF /= 'X').AND.&
   &(.NOT.LAGPHY))THEN
    CALL CPCFU(KST,KEND,KSTC,KENDC,KPCT,KSTGLO,LDLFSTEP,&
     &PDIFCQ, PDIFCS, PDIFTQ, PDIFTS,&
     &PFCCQL, PFCCQN, PFCSQL, PFCSQN,&
     &PFPLCL, PFPLCN, PFPLSL, PFPLSN,&
     &PFRMH,PFRSO, PFRSOC, PFRTH, PFRTHC,PFDIS(1,NFLEVG),&
     &ZSTRCU, ZSTRCV, ZSTRDU, ZSTRDV, ZSTRTU, ZSTRTV,&
     &PDELP0(1,1),PNEB,PQICE,PQLI,PRE0(1,NFLEVG),PSNS,&
     &PSVT0,PQT0,PWS,PFEVL,PFEVN,&
     &PCLCT,PCLCH,PCLCM,PCLCL,PCLCC,&
     &PFCLL,PFCLN,PFCS,PFONTE,PFCHSP,PFLWSP,PRUISS,&
     &PRUISP,PFEVV,PFTR,PRUISL,PFGEL,PFGELS,&
     &PFRSODS,PFRSOPS,PFRSOPT,PFRSOLU,PFRTHDS)
  ENDIF

!*    2.3   CUMUL OF COUPLED FIELDS

  IF (LMOVPH.AND.(CDCONF /= 'X').AND.(.NOT.LDLNHSITER)) THEN
    CALL WMCUM(NPROMA,KST,KEND,PFRTH(1,1,1),KSTGLO)
  ENDIF

  IF((NFRCO /= 0).AND.(CDCONF /= 'X').AND.(.NOT.LAGPHY).AND.(.NOT.LDLNHSITER))&
   &THEN
    ILEVCO=NFLEVG
    CALL CUMCODM (ILEVCO,KST,KEND,KSTGLO,NTSSG,&
     &ZSTRDU(1,NFLEVG),ZSTRTU(1,NFLEVG),&
     &ZSTRDV(1,NFLEVG),ZSTRTV(1,NFLEVG),&
     &PFRTH,PFRSO,&
     &PFCLL,PFCLN,PFCS,&
     &PFEVL,PFEVN,&
     &PFPLCL(1,NFLEVG),PFPLCN(1,NFLEVG),&
     &PFPLSL(1,NFLEVG),PFPLSN(1,NFLEVG),&
     &PRUISS,PRUISP,PFRTHDS,&
     &PWP,PTCLS,PSNS,PTSOL)
  ENDIF

!*    2.4   INTERFACE FOR INSTANTANEOUS FLUXES

  IF (LXFU.AND.LDLDIAB.AND.(.NOT.LINITER).AND.(.NOT.LDLNHSITER)) THEN
    CALL CPXFU(KST,KEND,KSTC,KENDC,KPCT,KSTGLO,LDLRESET,&
     &PDIFCQ, PDIFCS, PDIFTQ, PDIFTS, PFPLCL, PFPLCN, PFPLSL, PFPLSN, PFRSO,&
     &PFRTH,  PCLCT,  ZSTRCU, ZSTRCV, ZSTRDU, ZSTRDV, ZSTRTU, ZSTRTV, PNEB,&
     &ZUCLS,  ZVCLS,  PTCLS,  PQCLS,  PRHCLS, PCLCH,  PCLCM,  PCLCL,  PCLCC,&
     &PFONTE, PFCHSP, PFLWSP, PFEVL,  PRUISP, PRUISS, PCAPE,  PMOCON, PCLPH,&
     &ZUGST,  ZVGST,  PFEVV,  PFTR,   PRUISL &
     &)
  ENDIF

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CPG_DIA
