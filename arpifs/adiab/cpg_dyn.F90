SUBROUTINE CPG_DYN( &
!---------------------------------------------------------------------
! - INPUT .
 & CDCONF, &
 & KST,KEND,KSTGLO, &
 & LDLNHSITER,LDFULLIMP,LDLADNMI, &
 & PDT, &
 & PGM,PGNORDL,PGNORDM,PRCORI,PRCORIC,PGOMVRL,PGOMVRM,PRATATX,PRATATH, &
 & POROG,POROGL,POROGM,POROGLL,POROGMM,POROGLM, &
 & PUT0,PVT0,PTT0,PQT0,PO3T0,PLT0,PIT0,PAT0,PSVT0,&
 & PSPDT0,PSVDT0,PSVDAUXT0,PSPT0, &
 & PDIVT0,PVORT0,PUT0L,PVT0L,PTT0L,PTT0M,PQT0L,PQT0M,PO3T0L,PO3T0M, &
 & PLT0L,PLT0M,PIT0L,PIT0M,PSVT0L,PSVT0M, &
 & PSPDT0L,PSPDT0M,PSVDT0L,PSVDT0M,PZSPT0L,PZSPT0M, &
 & PRE0,PRE0F,PRDELP0,PLNPR0,PALPH0, &
 & PLHU0,PLHV0, &
 & PHI0,PHIF0,PCP0,PR0, &
 & PKAP0,PRRED0,PRTR0,PEVEL0,PVVEL0,PSDVBC0,PKENE0, &
 & PSGRTL,PSGRTM,PGPHL,PGPHM,PGRAWL,PGRAWM, &
 & PE3Y,PERR,PEGHL,PEGHM, &
 & PVCRSSA0F,PVCASRS0F,PVCASRS0H,PVCW0F, &
 & PUT9,PVT9,PTT9,PQT9,PO3T9,PLT9,PIT9,PAT9,PSVT9, &
 & PSPDT9,PSVDT9,PSVDAUXT9,PDIVT9,PSPT9,PTT9L,PTT9M, &
 & PSPDT9L,PSPDT9M,PZSPT9L,PZSPT9M, &
 & PRE9F,PLNPR9, &
 & PLHU9,PLHV9, &
 & PVCRSSA9F,PVCASRS9F, &
 & PITM,PTSOL,PQSOL, &
!---------------------------------------------------------------------
! - INPUT/OUTPUT .
 & PUL9,PVL9,PTL9,PQL9, &
 & PO3L9,PO3SPL9,PLL9,PIL9,PAL9,PSVL9,PCL9, &
 & PVWVL9,PSVDAUXL9,PSPDL9, &
 & PUL0,PVL0,PTL0,PX9, &
 & PVWVL0,PSPDL0,PYL9, &
 !---- PC_NOTR iterative scheme arrays , ( jv, 03/2002) --
 & PCUL9  ,PCVL9  ,PCTL9, &
 & PCSPDL9,PCSVDL9,PCSPL9,&
 !--------------------------------------------------------
 & PULP9,PVLP9,PTLP9,PQLP9, &
 & PO3LP9,PLLP9,PILP9,PALP9, &
 & PVCRSSAL9, &
 & PUT1,PVT1,PTT1,PQT1,PO3T1,PLT1,PIT1,PAT1,PSPT1,PSVT1,&
 & PSPDT1,PVWVT1,PSVDAUXT1,PYT1, &
 !---- PC_NOTR iterative scheme arrays , ( jv, 03/2002) --
 & PCUT1  , PCVT1  , PCTT1, & 
 & PCSPDT1, PCSVDT1, PCSPT1, &
 !--------------------------------------------------------
 & PB2VCVWEI, &
 & PEDOTT9,PUNLT9,PVNLT9,PTNLT9,PSPNLT9,PSPDNLT9,PVWVNLT9,PYNLT9,PNHXT9, &
 !---- iterative schemes arrays , ( jv, 03/2002) --
 & PCUNLT9 ,PCVNLT9 ,PCTNLT9 ,PCSPDNLT9 ,PCVWVNLT9 ,PCSVDAUXT9,PCSPNLT9, &
 & PCUNLT99,PCVNLT99,PCTNLT99,PCSPDNLT99,PCVWVNLT99,PCSPNLT99, &
!---------------------------------------------------------------------
! - OUTPUT .
 & PURL0,PVRL0,PWRL0,PURL9,PVRL9, &
 & PUSIC,PVSIC,PTSIC,PSPSIC,PSPDSIC,PVWVSIC, &
 & PURL,PVRL,PWRL, &
 & PD3Y0, &
!---------------------------------------------------------------------
! - INPUT-TEST .
 & CDLOCK)

#include "tsmbkind.h"

USE YOEPHY   , ONLY : LEPHYS
USE YOMCT0   , ONLY : LSLAG    ,LTWOTL   ,NCONF    ,LNHDYN   ,LVERCOR ,LPC_OLD
USE YOMCT3   , ONLY : NSTEP
USE YOMDIM   , ONLY : NPROMA   ,NPROMNH  ,NPROMVC  ,NFLEVG   ,NSLEVW  ,&
            &NFPASS   ,LGPO3    ,LSPO3    ,NFLSA    ,NFLEN
USE YOMDYN   , ONLY : LADVF    ,L2TLFF
USE YOMPHY   , ONLY : LMPHYS
USE YOMTRSL  , ONLY : NTRSLTYPE
USE YOPHLC   , ONLY : LSPHLC
USE TRAJECTORY,ONLY : LTRAJSAVE_SLAG, STORE_TRAJ_SLAG

#ifdef DOC
!**** *CPG_DYN* - Grid point calculations: non lagged dynamics.

!     Purpose.
!     --------
!           Grid point calculations non lagged dynamics.
!           + simple physics.

!           Remark concerning the names of the arrays containing
!           the derivatives of surface pressure variable:
!           the name is the same as in routine GPSPV in the current routine
!           (but not always in the callees).
!           For example the couple of arrays containing the components of
!           "rssavnabla ln(prehyds)" is called
!           (PZSPT0L;PZSPT0M) as in routine GPSPV.

!           Abbreviation "vwv" stands for "vertical wind variable".

!**   Interface.
!     ----------
!        *CALL* *CPG_DYN(...)*

!        Explicit arguments :
!        --------------------

!     INPUT:
!     ------
!        CDCONF    : configuration.
!        KST       : first element of work.
!        KEND      : last element of work.
!        KSTGLO    : global offset.
!        LDLNHSITER: .T.: NH iteration after Bubnova et al. (1995).
!        LDFULLIMP : .T.: predictor-corrector timestepping activated.
!        LDLADNMI  : .T. if adiabatic NNMI iteration.
!        PDT       : For a leap-frog scheme (three time level scheme):
!                     'dt' at the first time-step, '2 dt' otherwise.
!                    For a 2TL SL scheme: timestep 'dt'.
!        PGM       : mapping factor.
!        PGNORDL   : zonal component ("Gnordl") of the unit vector
!                    directed towards the true North pole.
!        PGNORDM   : meridian component ("Gnordm") of the unit vector
!                    directed towards the true North pole.
!        PRCORI    : Coriolis parameter "f = 2 Omega sin(theta)".
!        PRCORIC   : 2 Omega cos(theta).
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
!        PUT0      : zonal wind time t on layers.
!        PVT0      : meridian wind time t on layers.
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
!        PDIVT0    : divergence at t.
!        PVORT0    : vorticity at t.
!        PUT0L     : zonal component of "rssavnabla U-wind" at t.
!        PVT0L     : zonal component of "rssavnabla V-wind" at t.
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
!        PZSPT0L   : zonal component of "rssavnabla ln(prehyds)" at t.
!        PZSPT0M   : meridian component of "rssavnabla ln(prehyds)" at t.
!        PRE0      : hydrostatic pressure "prehyd" on interlayers at time t.
!        PRE0F     : hydrostatic pressure "prehyd" on layers at time t.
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
!        PE3Y      : stranger: "Y" (combined 2*Y(0) - Y(9)).
!        PERR      : stranger: "reduced" gas constant level 0.
!        PEGHL     : stranger:  interlayer x-comp of "rssavnabla gz" level 0.
!        PEGHM     : stranger:  interlayer y-comp of "rssavnabla gz" level 0.
!        PVCRSSA0F : "rs/a" on layers at t.
!        PVCASRS0F : "a/rs" on layers at t.
!        PVCASRS0H : "a/rs" on interlayers at t.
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
!        PSVDAUXT9 : auxiliary NH variable "d3" at t-dt (if NVDVAR=4).
!        PDIVT9    : divergence at t-dt.
!        PSPT9     : "ln(prehyds)" at t-dt.
!        PTT9L     : zonal component of "rssavnabla T" at t-dt.
!        PTT9M     : meridian component of "rssavnabla T" at t-dt.
!        PSPDT9L   : zonal component of "rssavnabla P" at t-dt (NH).
!        PSPDT9M   : meridian component of "rssavnabla P" at t-dt (NH).
!        PZSPT9L   : zonal component of "rssavnabla ln(prehyds)" at t-dt.
!        PZSPT9M   : meridian component of "rssavnabla ln(prehyds)" at t-dt.
!        PRE9F     : hydrostatic pressure "prehyd" on layers at time t-dt.
!        PLNPR9    : "delta" on layers at time t-dt.
!        PLHU9     : zonal wind time t-dt on interlayers.
!        PLHV9     : meridian wind time t-dt on interlayers.
!        PVCRSSA9F : "rs/a" on layers at t-dt.
!        PVCASRS9F : "a/rs" on layers at t-dt.
!        PITM      : land-sea mask.
!        PTSOL     : surface temperature.
!        PQSOL     : surface specific humidity.

!     INPUT/OUTPUT:
!     -------------
!        Following variables of "SLBUF1" buffer:
!                    PUL9,PVL9,PTL9,PQL9,
!                    PO3L9,PO3SPL9,PLL9,PIL9,PAL9,PSVL9,PCL9,
!                    PVWVL9,PSVDAUXL9,PSPDL9,
!                    PUL0,PVL0,PTL0,PX9,
!                    PVWVL0,PSPDL0,PYL9,PC[X]L9
!                    PULP9,PVLP9,PTLP9,PQLP9,
!                    PO3LP9,PLLP9,PILP9,PALP9,PVCRSSAL9.
!                    Quantities to be interpolated (SL interpolations);
!                    see routine LACDYN for detailed comments
!                    (they have the same name in LACDYN).
!        PUT1      : t+dt term for the U-wind equation.
!                    (as input contains the non lagged physics).
!        PVT1      : t+dt term for the V-wind equation.
!                    (as input contains the non lagged physics).
!        PTT1      : t+dt term for the temperature equation.
!                    (as input contains the non lagged physics).
!        PQT1      : t+dt term for the humidity equation.
!                    (as input contains the non lagged physics).
!        PO3T1     : t+dt term for the thermodynamic ozon equation.
!                    (as input contains the non lagged physics).
!        PLT1      : t+dt term for the liquid water equation.
!                    (as input contains the non lagged physics).
!        PIT1      : t+dt term for the ice equation.
!                    (as input contains the non lagged physics).
!        PAT1      : t+dt term for the cloud fraction equation.
!                    (as input contains the non lagged physics).
!        PSPT1     : t+dt term for the continuity equation.
!                    (as input contains the non lagged physics).
!        PSVT1     : t+dt term for the passive scalars equation.
!                    (as input contains the non lagged physics).
!        PSPDT1    : t+dt term for the "P" equation.
!                    (as input contains the non lagged physics).
!        PVWVT1    : t+dt term for the "vwv" equation.
!                    (as input contains the non lagged physics).
!        PSVDAUXT1 : t+dt term for the "d3" equation.
!                    (as input contains the non lagged physics).
!        PYT1      : t+dt term and other final point terms
!                    for the Y-term in s.i. NH iterations.
!        PB2VCVWEI : weight for vertical integrals, at "t", on layers.
!        PEDOTT9   : "etadot" at t-dt.
!        PUNLT9    : nonlinear term in U-equn at t-dt. (predictor)
!        PVNLT9    : nonlinear term in V-equn at t-dt. (predictor)
!        PTNLT9    : nonlinear term in T-equn at t-dt. (predictor)
!        PSPNLT9   : nonlinear term in ps-equn at t-dt. (predictor)
!        PSPDNLT9  : nonlinear term in "P"-equn at t-dt. (predictor)
!        PVWVNLT9  : nonlinear term in "vwv"-equn at t-dt. (predictor)
!        PYNLT9    : nonlinear term in Y-corr. s.-i. at t-dt. (predictor)
!        PNHXT9    : term X at t-dt for extrapolations if d4 in NH.

!        PCUNLT9   : nonlinear term in U-equn at t. (corrector)
!        PCVNLT9   : nonlinear term in V-equn at t. (corrector)
!        PCTNLT9   : nonlinear term in T-equn at t. (corrector)
!        PCSPDNLT9 : nonlinear term in "P"-equn at t. (corrector)
!        PCVWVNLT9 : nonlinear term in "vwv"-equn at t. (corrector)
!        PCSVDAUXT9: term d3+X-d4 at t used if d4 in NH. (corrector)
!        PCSPNLT9  : nonlinear term in continuity-equn at t (corrector)

!        PCUNLT99  : nonlinear term in U-equn at t+dt/2. (corrector)
!        PCVNLT99  : nonlinear term in V-equn at t+dt/2. (corrector)
!        PCTNLT99  : nonlinear term in T-equn at t+dt/2. (corrector)
!        PCSPDNLT99: nonlinear term in "P"-equn at t+dt/2. (corrector)
!        PCVWVNLT99: nonlinear term in "vwv"-equn at t+dt/2. (corrector)
!        PCSPNLT99 : nonlinear term in continuity-equn at t+dt/2 (corrector)

!     OUTPUT:
!     -------
!        Following variables of "SLBUF1" buffer:
!                    PURL0,PVRL0,PWRL0,PURL9,PVRL9.
!                    Quantities to be interpolated (SL interpolations);
!                    see routine LACDYN for detailed comments
!                    (they have the same name in LACDYN).
!        PUSIC     : SI term for U-wind equation.
!        PVSIC     : SI term for V-wind equation.
!        PTSIC     : SI term for temperature equation.
!        PSPSIC    : SI term for continuity equation.
!        PSPDSIC   : SI term for "P" equation.
!        PVWVSIC   : SI term for "vwv" equation.
!        PURL      : U-component of the wind used for the
!                    research of the medium and origin points.
!                    (to be used at the arrival point)
!        PVRL      : V-component of the wind used for the
!                    research of the medium and origin points.
!                    (to be used at the arrival point)
!        PWRL      : etadot-component of the wind used for the
!                    research of the medium and origin points.
!                    (to be used at the arrival point)
!        PD3Y0     : term 'Y' at t.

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
!        K. YESSAD after part 7 of CPG. 

!     Modifications.
!     --------------
!      Original : 2001-08-09
!      04 JAN 2002: K.YESSAD - pruning; thin layer hyp relaxation for SL.
!      Modified 03-2002  J.Vivoda : PC schemes for NH dynamics (LPC_XXXX keys)
!      Modified 09-2002  P.Smolikova : variable d4 in NH
!      Modified 08-2002 C. Smith : use "w" as prognostic variable in the
!       semi-lag advection of vertical divergence in the NH model.
!      Modified 01-2003  P.Smolikova : variable d4 in 2tl PC NH
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * INPUT:
CHARACTER*1,INTENT(IN):: CDCONF
INTEGER_M,INTENT(IN)  :: KST
INTEGER_M,INTENT(IN)  :: KEND
INTEGER_M,INTENT(IN)  :: KSTGLO
LOGICAL,INTENT(IN)    :: LDLNHSITER
LOGICAL,INTENT(IN)    :: LDFULLIMP
LOGICAL,INTENT(IN)    :: LDLADNMI
REAL_B,INTENT(IN)     :: PDT
! * geographical quantities.
REAL_B,INTENT(IN)     :: PGM(NPROMA)
REAL_B,INTENT(IN)     :: PGNORDL(NPROMA)
REAL_B,INTENT(IN)     :: PGNORDM(NPROMA)
REAL_B,INTENT(IN)     :: PRCORI(NPROMA)
REAL_B,INTENT(IN)     :: PRCORIC(NPROMA)
REAL_B,INTENT(IN)     :: PGOMVRL(NPROMA)
REAL_B,INTENT(IN)     :: PGOMVRM(NPROMA)
REAL_B,INTENT(IN)     :: PRATATX(NPROMA)
REAL_B,INTENT(IN)     :: PRATATH(NPROMA)
REAL_B,INTENT(IN)     :: POROG(NPROMA)
REAL_B,INTENT(IN)     :: POROGL(NPROMA)
REAL_B,INTENT(IN)     :: POROGM(NPROMA)
REAL_B,INTENT(IN)     :: POROGLL(NPROMNH)
REAL_B,INTENT(IN)     :: POROGMM(NPROMNH)
REAL_B,INTENT(IN)     :: POROGLM(NPROMNH)
! * t quantities.
REAL_B,INTENT(IN)     :: PUT0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PVT0(NPROMA,NFLEVG)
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
REAL_B,INTENT(IN)     :: PDIVT0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PVORT0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PUT0L(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PVT0L(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PTT0L(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PTT0M(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PQT0L(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PQT0M(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PO3T0L(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PO3T0M(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PLT0L(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PLT0M(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PIT0L(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PIT0M(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PSVT0L(NPROMA,NFLEVG,NFPASS)
REAL_B,INTENT(IN)     :: PSVT0M(NPROMA,NFLEVG,NFPASS)
REAL_B,INTENT(IN)     :: PSPDT0L(NPROMNH,NFLEVG)
REAL_B,INTENT(IN)     :: PSPDT0M(NPROMNH,NFLEVG)
REAL_B,INTENT(IN)     :: PSVDT0L(NPROMNH,NFLEVG)
REAL_B,INTENT(IN)     :: PSVDT0M(NPROMNH,NFLEVG)
REAL_B,INTENT(IN)     :: PZSPT0L(NPROMA)
REAL_B,INTENT(IN)     :: PZSPT0M(NPROMA)
REAL_B,INTENT(IN)     :: PRE0(NPROMA,0:NFLEVG)
REAL_B,INTENT(IN)     :: PRE0F(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PRDELP0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PLNPR0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PALPH0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PLHU0(NPROMNH,0:NFLEVG)
REAL_B,INTENT(IN)     :: PLHV0(NPROMNH,0:NFLEVG)
REAL_B,INTENT(IN)     :: PHI0(NPROMA,0:NFLEVG)
REAL_B,INTENT(IN)     :: PHIF0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PCP0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PR0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PKAP0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PRRED0(NPROMNH,NFLEVG)
REAL_B,INTENT(IN)     :: PRTR0(NPROMNH,NFLEVG)
REAL_B,INTENT(IN)     :: PEVEL0(NPROMA,0:NFLEVG)
REAL_B,INTENT(IN)     :: PVVEL0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PSDVBC0(NPROMA,0:NFLEVG)
REAL_B,INTENT(IN)     :: PKENE0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PSGRTL(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PSGRTM(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PGPHL(NPROMNH,0:NFLEVG)
REAL_B,INTENT(IN)     :: PGPHM(NPROMNH,0:NFLEVG)
REAL_B,INTENT(IN)     :: PGRAWL(NPROMNH,0:NFLEVG)
REAL_B,INTENT(IN)     :: PGRAWM(NPROMNH,0:NFLEVG)
REAL_B,INTENT(IN)     :: PE3Y(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PERR(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PEGHL(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PEGHM(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PVCRSSA0F(NPROMVC,NFLEVG)
REAL_B,INTENT(IN)     :: PVCASRS0F(NPROMVC,NFLEVG)
REAL_B,INTENT(IN)     :: PVCASRS0H(NPROMVC,0:NFLEVG)
REAL_B,INTENT(IN)     :: PVCW0F(NPROMVC,NFLEVG)
! * t-dt quantities.
REAL_B,INTENT(IN)     :: PUT9(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PVT9(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PTT9(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PQT9(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PO3T9(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PLT9(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PIT9(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PAT9(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PSVT9(NPROMA,NFLEVG,NFPASS)
REAL_B,INTENT(IN)     :: PSPDT9(NPROMNH,NFLEVG)
REAL_B,INTENT(IN)     :: PSVDT9(NPROMNH,NFLEVG)
REAL_B,INTENT(IN)     :: PSVDAUXT9(NPROMNH,NFLEVG)
REAL_B,INTENT(IN)     :: PDIVT9(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PSPT9(NPROMA)
REAL_B,INTENT(IN)     :: PTT9L(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PTT9M(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PSPDT9L(NPROMNH,NFLEVG)
REAL_B,INTENT(IN)     :: PSPDT9M(NPROMNH,NFLEVG)
REAL_B,INTENT(IN)     :: PZSPT9L(NPROMA)
REAL_B,INTENT(IN)     :: PZSPT9M(NPROMA)
REAL_B,INTENT(IN)     :: PRE9F(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PLNPR9(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PLHU9(NPROMNH,0:NFLEVG)
REAL_B,INTENT(IN)     :: PLHV9(NPROMNH,0:NFLEVG)
REAL_B,INTENT(IN)     :: PVCRSSA9F(NPROMVC,NFLEVG)
REAL_B,INTENT(IN)     :: PVCASRS9F(NPROMVC,NFLEVG)
! * surface quantities.
REAL_B,INTENT(IN)     :: PITM(NPROMA)
REAL_B,INTENT(IN)     :: PTSOL(NPROMA)
REAL_B,INTENT(IN)     :: PQSOL(NPROMA)

! * INPUT/OUTPUT:
! * content of buffer "SLB1" for SL interpolations.
REAL_B,INTENT(INOUT)  :: PUL9(NPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT)  :: PVL9(NPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT)  :: PTL9(NPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT)  :: PQL9(NPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT)  :: PO3L9(NPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT)  :: PO3SPL9(NPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT)  :: PLL9(NPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT)  :: PIL9(NPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT)  :: PAL9(NPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT)  :: PSVL9(NPROMA,NFLSA:NFLEN,NFPASS)
REAL_B,INTENT(INOUT)  :: PCL9(NPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT)  :: PVWVL9(NPROMNH,NFLSA:NFLEN)
REAL_B,INTENT(INOUT)  :: PSVDAUXL9(NPROMNH,NFLSA:NFLEN)
REAL_B,INTENT(INOUT)  :: PSPDL9(NPROMNH,NFLSA:NFLEN)
REAL_B,INTENT(INOUT)  :: PUL0(NPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT)  :: PVL0(NPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT)  :: PTL0(NPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT)  :: PX9(NPROMA)
REAL_B,INTENT(INOUT)  :: PVWVL0(NPROMNH,NFLSA:NFLEN)
REAL_B,INTENT(INOUT)  :: PSPDL0(NPROMNH,NFLSA:NFLEN)
REAL_B,INTENT(INOUT)  :: PYL9(NPROMNH,NFLSA:NFLEN)

REAL_B,INTENT(INOUT)  :: PCUL9(NPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT)  :: PCVL9(NPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT)  :: PCTL9(NPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT)  :: PCSPL9(NPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT)  :: PCSPDL9(NPROMNH,NFLSA:NFLEN)
REAL_B,INTENT(INOUT)  :: PCSVDL9(NPROMNH,NFLSA:NFLEN)

REAL_B,INTENT(INOUT)  :: PULP9(NPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT)  :: PVLP9(NPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT)  :: PTLP9(NPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT)  :: PQLP9(NPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT)  :: PO3LP9(NPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT)  :: PLLP9(NPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT)  :: PILP9(NPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT)  :: PALP9(NPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT)  :: PVCRSSAL9(NPROMVC,NFLSA:NFLEN)
! * content of buffer "SLB2".
REAL_B,INTENT(INOUT)  :: PUT1(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PVT1(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PTT1(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PQT1(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PO3T1(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PLT1(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PIT1(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PAT1(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PSPT1(NPROMA)
REAL_B,INTENT(INOUT)  :: PSVT1(NPROMA,NFLEVG,NFPASS)
REAL_B,INTENT(INOUT)  :: PSPDT1(NPROMNH,NFLEVG)
REAL_B,INTENT(INOUT)  :: PVWVT1(NPROMNH,NSLEVW:NFLEVG)
REAL_B,INTENT(INOUT)  :: PSVDAUXT1(NPROMNH,NFLEVG)
REAL_B,INTENT(INOUT)  :: PYT1(NPROMNH,NFLEVG)

REAL_B,INTENT(INOUT)  :: PCUT1(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PCVT1(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PCTT1(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PCSPT1(NPROMA)
REAL_B,INTENT(INOUT)  :: PCSPDT1(NPROMNH,NFLEVG)
REAL_B,INTENT(INOUT)  :: PCSVDT1(NPROMNH,NFLEVG)

REAL_B,INTENT(INOUT)  :: PB2VCVWEI(NPROMVC,NFLEVG)
REAL_B,INTENT(INOUT)  :: PEDOTT9(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PUNLT9(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PVNLT9(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PTNLT9(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PSPNLT9(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PVWVNLT9(NPROMNH,NSLEVW:NFLEVG)
REAL_B,INTENT(INOUT)  :: PSPDNLT9(NPROMNH,NFLEVG)
REAL_B,INTENT(INOUT)  :: PYNLT9(NPROMNH,NFLEVG)
REAL_B,INTENT(INOUT)  :: PNHXT9(NPROMNH,NFLEVG)

REAL_B,INTENT(INOUT) ::  PCUNLT9(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PCVNLT9(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PCTNLT9(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PCSPDNLT9(NPROMNH,NFLEVG)
REAL_B,INTENT(INOUT) ::  PCVWVNLT9(NPROMNH,NSLEVW:NFLEVG)
REAL_B,INTENT(INOUT) ::  PCSPNLT9(NPROMA,NFLEVG)

REAL_B,INTENT(INOUT) ::  PCUNLT99(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PCVNLT99(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PCTNLT99(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PCSPDNLT99(NPROMNH,NFLEVG)
REAL_B,INTENT(INOUT) ::  PCVWVNLT99(NPROMNH,NSLEVW:NFLEVG)
REAL_B,INTENT(INOUT) ::  PCSVDAUXT9(NPROMNH,NFLEVG)
REAL_B,INTENT(INOUT) ::  PCSPNLT99(NPROMA,NFLEVG)

! * OUTPUT:
! * content of buffer "SLB1" for SL interpolations.
REAL_B,INTENT(OUT)    :: PURL0(NPROMA,NFLSA:NFLEN)
REAL_B,INTENT(OUT)    :: PVRL0(NPROMA,NFLSA:NFLEN)
REAL_B,INTENT(OUT)    :: PWRL0(NPROMA,NFLSA:NFLEN)
REAL_B,INTENT(OUT)    :: PURL9(NPROMA,NFLSA:NFLEN)
REAL_B,INTENT(OUT)    :: PVRL9(NPROMA,NFLSA:NFLEN)
! * content of buffer "SLB2".
REAL_B,INTENT(OUT)    :: PUSIC(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PVSIC(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PTSIC(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PSPSIC(NPROMA)
REAL_B,INTENT(OUT)    :: PSPDSIC(NPROMNH,NFLEVG)
REAL_B,INTENT(OUT)    :: PVWVSIC(NPROMNH,NSLEVW:NFLEVG)
REAL_B,INTENT(OUT)    :: PURL(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PVRL(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PWRL(NPROMA,NFLEVG)
! * other quantities.
REAL_B,INTENT(OUT)    :: PD3Y0(NPROMA,NFLEVG)

! * INPUT-TEST:
CHARACTER*7,INTENT(IN):: CDLOCK

!     ------------------------------------------------------------------

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IBLK

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'CPG_DYN') CALL ABOR1('CPG_DYN: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

IF(LDLNHSITER.AND.(LPC_OLD.AND.LNHDYN)) THEN

!
!*       1.    NHS iteration: corrective step.
!              -------------------------------

  CALL GNHSIM(KST,KEND,&
   &POROGL,POROGM,&
   &PUT0,PVT0,PTT0,PSPDT0,PSVDT0,PRE0F,PLHU0,PLHV0,PLNPR0,&
   &PE3Y,PERR,PEGHL,PEGHM,&
   &PSPDT1)

ELSEIF(LSLAG) THEN

!
!*       2.    Semi-lagrangian scheme
!              ----------------------


!*       2.1   Semi-lagrangian dynamics (not lagged part).

  CALL LACDYN(LDLNHSITER,CDCONF,LDFULLIMP &
   &,NPROMA,NPROMVC,NPROMNH,KST,KEND,NFPASS,PDT &
   &,PVCRSSA9F &
   &,PUT9,PVT9,PTT9,PRE9F,PQT9,PO3T9,PLT9 &
   &,PIT9,PAT9,PSVT9,PSVDT9,PSVDAUXT9,PSPDT9 &
   &,PDIVT9,PSPT9,PTT9L,PTT9M,PSPDT9L,PSPDT9M &
   &,PZSPT9L,PZSPT9M &
   &,PLHU9,PLHV9 &
   &,PVCRSSA0F,PVCASRS0F,PVCASRS0H,PVCW0F &
   &,PUT0,PVT0,PTT0,PQT0,PO3T0,PLT0,PIT0,PAT0 &
   &,PSVT0,PSVDT0,PSVDAUXT0,PSPDT0,PSPT0 &
   &,PUT0L,PVT0L,PTT0L &
   &,PSPDT0L,PZSPT0L &
   &,PDIVT0,PVORT0,PTT0M &
   &,PSPDT0M,PZSPT0M &
   &,PRE0,PRE0F,PLHU0,PLHV0 &
   &,PKAP0 &
   &,PLNPR0,PLNPR9,PALPH0,PRRED0,PRTR0 &
   &,PRDELP0,PEVEL0,PVVEL0,PSDVBC0,PSGRTL,PSGRTM &
   &,PGPHL,PGPHM,PGRAWL,PGRAWM &
   &,PGM,PGNORDL,PGNORDM,PRCORI,PRCORIC,PGOMVRL,PGOMVRM &
   &,PRATATX,PRATATH,POROG,POROGL,POROGM &
   &,POROGLL,POROGMM,POROGLM &
   &,PEDOTT9,PVCASRS9F,PUNLT9,PVNLT9,PTNLT9,PSPNLT9 &
   &,PVWVNLT9,PSPDNLT9,PYNLT9,PNHXT9 &
   !---- iterative scheme , (jv, 03/2002 ) ---
   &,PCUNLT9 , PCVNLT9 , PCTNLT9 , PCSPNLT9 ,PCVWVNLT9 &
   &,PCSVDAUXT9 ,PCSPDNLT9 ,PCUNLT99, PCVNLT99, PCTNLT99 &
   &,PCSPNLT99,PCVWVNLT99,PCSPDNLT99 &
   !------------------------------------------
   &,PVCRSSAL9 &
   &,PUL9,PVL9,PTL9,PQL9 &
   &,PO3L9,PO3SPL9,PLL9,PIL9,PAL9,PSVL9,PCL9 &
   &,PVWVL9,PSVDAUXL9,PSPDL9 &
   &,PUL0,PVL0,PTL0,PX9 &
   &,PVWVL0,PSPDL0,PYL9 &
   !---- PC_NOTR iterative scheme , (jv, 03/2002 ) ---
   &,PCUL9  ,PCVL9  ,PCTL9 &
   &,PCSPDL9,PCSVDL9,PCSPL9&
   !--------------------------------------------------
   &,PULP9,PVLP9,PTLP9,PQLP9 &
   &,PO3LP9,PLLP9,PILP9,PALP9 &
   &,PUT1,PVT1,PTT1,PSPT1 &
   &,PVWVT1,PSVDAUXT1,PSPDT1,PYT1 &
   !---- PC_NOTR iterative scheme , (jv, 03/2002 ) ---
   &,PCUT1 , PCVT1 , PCTT1 & 
   &,PCSPDT1, PCSVDT1, PCSPT1 & 
   !--------------------------------------------------
   &,PB2VCVWEI &
   &,PURL0,PVRL0,PWRL0,PURL9,PVRL9 &
   &,PUSIC,PVSIC,PTSIC,PVWVSIC,PSPDSIC,PSPSIC &
   &,PURL,PVRL,PWRL &
   &,'LACDYN')

!*       2.2   Simple physics.

  IF ((.NOT.LDLADNMI).AND.(.NOT.(LMPHYS.OR.LEPHYS)).AND.LSPHLC) THEN
    IF (LTWOTL) THEN
      CALL VDIFLCZ (KST,KEND,NPROMA,NFLEVG &
       &,PDT &
       &,PITM &
       &,PHI0,PHIF0,PCP0,PR0,PRDELP0 &
       &,PUT0,PVT0,PTT0,PRE0 &
       &,PUT0,PVT0,PTT0 &
       &,PUT1,PVT1,PTT1)
    ELSE
      CALL VDIFLCZ (KST,KEND,NPROMA,NFLEVG &
       &,PDT &
       &,PITM &
       &,PHI0,PHIF0,PCP0,PR0,PRDELP0 &
       &,PUT0,PVT0,PTT0,PRE0 &
       &,PUT9,PVT9,PTT9 &
       &,PUT1,PVT1,PTT1)
    ENDIF
  ENDIF

!*       2.3   Stores some variables for AD/TL.

  IF (LTRAJSAVE_SLAG .AND. NTRSLTYPE==2) THEN
    CALL GSTATS(15,0)
    IBLK=(KSTGLO-1)/NPROMA+1
    CALL STORE_TRAJ_SLAG(&
     &PUL9(1,1),PVL9(1,1),PTL9(1,1),PQL9(1,1),PO3L9(1,1),PCL9(1,1),&
     &PUL0(1,1),PVL0(1,1),PTL0(1,1),&
     &PUT1,PVT1,&
     &PURL0(1,1),PVRL0(1,1),PWRL0(1,1),&
     &PURL,PVRL,PWRL,PX9,&
     &NSTEP,IBLK,KST,KEND)
    CALL GSTATS(15,1)
  ENDIF

ELSE

!
!*       3.    Eulerian scheme.
!              ----------------

  IF(LNHDYN) THEN

!*       3.1   Eulerian NH dynamics (not lagged part).

    CALL GNHDYN(CDCONF &
     &,NPROMA,KST,KEND,NFPASS,PDT &
     &,PUT0,PVT0,PTT0,PQT0,PLT0,PIT0,PVORT0,PDIVT0,PSVT0 &
     &,PTSOL,PQSOL &
     &,PUT0L,PVT0L,PTT0L,PQT0L,PZSPT0L,PSVT0L,POROGL,POROGM &
     &,PTT0M,PQT0M,PZSPT0M,PSVT0M,POROGLL,POROGMM,POROGLM &
     &,PSPDT0,PSVDT0,PSVDAUXT0,PRRED0,PLHU0,PLHV0 &
     &,PSPDT0L,PSPDT0M,PSVDT0L,PSVDT0M,PLT0L,PLT0M,PIT0L,PIT0M &
     &,PUT9,PVT9,PDIVT9,PTT9,PRE9F &
     &,PSPDT9,PSVDT9,PSVDAUXT9,PLHU9,PLHV9 &
     &,PTT9L,PZSPT9L,PSPDT9L,PTT9M,PZSPT9M,PSPDT9M &
     &,PRCORI,PGM,PRATATH,PRATATX,PSDVBC0,PKENE0,PEVEL0,PVVEL0 &
     &,PSGRTL,PSGRTM,PGPHL,PGPHM,PGRAWL,PGRAWM &
     &,PRE0,PRE0F,PRDELP0,PLNPR0,PLNPR9,PALPH0 &
     &,PRTR0,PKAP0 &
     &,PUT1,PVT1,PTT1,PQT1,PLT1,PIT1 &
     &,PSPDT1,PVWVT1,PSVDAUXT1,PSPT1,PSVT1 &
     &,PD3Y0 &
     &,PUSIC,PVSIC,PTSIC,PSPSIC,PSPDSIC,PVWVSIC &
     &,'GNHDYN')
  ELSE

!*       3.2   Eulerian hydrostatic dynamics (not lagged part).

    CALL CPDYN(CDCONF &
     &,LVERCOR &
     &,NPROMA,NPROMVC,KST,KEND,NFPASS,PDT &
     &,PUT0,PVT0,PTT0,PQT0,PO3T0,PLT0,PIT0,PVORT0,PDIVT0,PSVT0 &
     &,PTSOL,PQSOL &
     &,PUT0L,PVT0L,PTT0L,PTT0M,PQT0L,PQT0M,PO3T0L,PO3T0M &
     &,PLT0L,PLT0M,PIT0L,PIT0M,PZSPT0L,PZSPT0M,PSVT0L,PSVT0M &
     &,PUT9,PVT9 &
     &,PDIVT9,PTT9L,PTT9M,PZSPT9L,PZSPT9M &
     &,PGNORDL,PGNORDM &
     &,PRCORI,PRCORIC,PGM,PRATATH,PRATATX &
     &,PSDVBC0,PKENE0,PEVEL0,PVVEL0,PSGRTL,PSGRTM &
     &,PVCASRS0F,PVCASRS0H,PVCW0F &
     &,PRE0,PRDELP0,PKAP0 &
     &,PUT1,PVT1,PTT1,PQT1,PO3T1,PLT1,PIT1,PSPT1,PSVT1 &
     &,PUSIC,PVSIC,PTSIC,PSPSIC &
     &,'CPDYN')
  ENDIF

!*       3.3   Simple physics.

  IF ((.NOT.LDLADNMI).AND.(.NOT.(LMPHYS.OR.LEPHYS)).AND.LSPHLC) THEN
    CALL VDIFLCZ (KST,KEND,NPROMA,NFLEVG &
     &,PDT &
     &,PITM &
     &,PHI0,PHIF0,PCP0,PR0,PRDELP0 &
     &,PUT0,PVT0,PTT0,PRE0 &
     &,PUT9,PVT9,PTT9 &
     &,PUT1,PVT1,PTT1)
  ENDIF

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CPG_DYN
