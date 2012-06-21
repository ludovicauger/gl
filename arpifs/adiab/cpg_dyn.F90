SUBROUTINE CPG_DYN( &
 !---------------------------------------------------------------------
 ! - INPUT .
 & CDCONF, &
 & KST,KEND,KSTGLO, &
 & LDLNHSITER,LDLADNMI, &
 & PDT, &
 & PGM,PGNORDL,PGNORDM,PRCORI,PRCORIC,PGOMVRL,PGOMVRM,PRATATX,PRATATH, &
 & POROG,POROGL,POROGM,POROGLL,POROGMM,POROGLM, &
 & PGMV,PGMVS,PGFL,&
 & PZSPT0L,PZSPT0M, &
 & PRE0,PRE0F,PRDELP0,PLNPR0,PALPH0, &
 & PLHU0,PLHV0, &
 & PHI0,PHIF0,PCP0,PR0, &
 & PKAP0,PRRED0,PRTR0,PEVEL0,PVVEL0,PSDVBC0,PKENE0, &
 & PSGRTL,PSGRTM,PGPHL,PGPHM,PGRAWL,PGRAWM, &
 & PE3Y,PERR,PEGHL,PEGHM, &
 & PVCRSSA0F,PVCASRS0F,PVCASRS0H,PVCW0F, &
 & PZZSPT9L,PZZSPT9M, &
 & PRE9F,PLNPR9, &
 & PLHU9,PLHV9, &
 & PVCRSSA9F, &
 & PITM,PTSOL,PQSOL, &
 !---------------------------------------------------------------------
 ! - INPUT/OUTPUT .
 & PUL9,PVL9,PTL9,PGFLL9, &
 & PGFLSPL9,PCL9, &
 & PVWVL9,PSVDAUXL9,PSPDL9, &
 & PUL0,PVL0,PTL0,PX9, &
 & PVWVL0,PSPDL0,PYL9, &
 !---- PC_NOTR iterative scheme arrays , ( jv, 03/2002) --
 & PCUL9  ,PCVL9  ,PCTL9, &
 & PCSPDL9,PCSVDL9,PCSPL9,&
 !--------------------------------------------------------
 & PULP9,PVLP9,PTLP9,PGFLLP9, &
 & PVCRSSAL9, &
 & PGMVT1,PGMVT1S,PGFLT1, &
 & PSVDAUXT1,PYT1, &
 !---- PC_NOTR iterative scheme arrays , ( jv, 03/2002) --
 & PCUT1  , PCVT1  , PCTT1,  &
 & PCSPDT1, PCSVDT1, PCSPT1, &
 !--------------------------------------------------------
 & PB2VCVWEI, &
 !---- iterative schemes arrays , ( jv, 03/2002) --
 & PCUNLT99,PCVNLT99,PCTNLT99,PCSPDNLT99,PCVWVNLT99,PCVWVTOPNLT99,PCSPNLT99, &
 !---------------------------------------------------------------------
 ! - OUTPUT .
 & PURL0,PVRL0,PWRL0,PURL9,PVRL9, &
 & PDBBCL9,PDPHIL9,PGWSL9, &
 & PUSIC,PVSIC,PTSIC,PSPSIC,PSPDSIC,PVWVSIC,PVWVTOPSIC, &
 & PURL,PVRL,PWRL, &
 & PDBBCT1,PDPHIT1, &
 & PD3Y0, &
 & PB1_DEF0,PB2_DEF0, &
 !---------------------------------------------------------------------
 ! - INPUT-TEST .
 & CDLOCK)  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOEPHY   , ONLY : LEPHYS
USE YOMCT0   , ONLY : LSLAG    ,LTWOTL   ,LNHDYN   ,LVERCOR ,&
 & LPC_OLD     
USE YOMCT3   , ONLY : NSTEP
USE YOMDIM   , ONLY : NPROMA   ,NPROMNH  ,NPROMVC  ,NFLEVG   ,NPROMNH_GWADV ,&
 & NFLSA    ,NFLEN  
USE YOM_YGFL , ONLY : YGFL
USE YOMPHY   , ONLY : LMPHYS
USE YOMTRSL  , ONLY : NTRSLTYPE
USE YOPHLC   , ONLY : LSPHLC
USE TRAJECTORY,ONLY : LTRAJSAVE_SLAG, STORE_TRAJ_SLAG
USE YOMGMV   , ONLY : NDIMGMV,NDIMGMVS,YT0,YT1,YT9,YAUX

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
!        PGMV      : 
!        PGMVS     : 
!        PGFL      : unified_treatment grid-point fields at t.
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
!        PZZSPT9L  : zonal component of "rssavnabla ln(prehyds)" at t-dt.
!        PZZSPT9M  : meridian component of "rssavnabla ln(prehyds)" at t-dt.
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
!                    PUL9,PVL9,PTL9,PGFLL9,PGFLSPL9
!                    PCL9,
!                    PVWVL9,PSVDAUXL9,PSPDL9,
!                    PUL0,PVL0,PTL0,PX9,
!                    PVWVL0,PSPDL0,PYL9,PC[X]L9
!                    PULP9,PVLP9,PTLP9,PGFLLP9,
!                    PVCRSSAL9.
!                    Quantities to be interpolated (SL interpolations);
!                    see routine LACDYN for detailed comments
!                    (they have the same name in LACDYN).
!        PGFLT1    : t+dt term for the unified_treatment of grid-point fields
!                    (as input contains the non lagged physics).
!        PSVDAUXT1 : t+dt term for the "d3" equation.
!                    (as input contains the non lagged physics).
!        PYT1      : t+dt term and other final point terms
!                    for the Y-term in s.i. NH iterations.
!        PB2VCVWEI : weight for vertical integrals, at "t", on layers.
!        PCUNLT99  : nonlinear term in U-equn at t+dt/2. (corrector)
!        PCVNLT99  : nonlinear term in V-equn at t+dt/2. (corrector)
!        PCTNLT99  : nonlinear term in T-equn at t+dt/2. (corrector)
!        PCSPDNLT99: nonlinear term in "P"-equn at t+dt/2. (corrector)
!        PCVWVNLT99: nonlinear term in "vwv"-equn at t+dt/2. (corrector)
!        PCVWVTOPNLT99: top nonlinear term in "vwv"-equn at t+dt/2. (corrector)
!        PCSPNLT99 : nonlinear term in continuity-equn at t+dt/2 (corrector)

!     OUTPUT:
!     -------
!        Following variables of "SLBUF1" buffer:
!                    PURL0,PVRL0,PWRL0,PURL9,PVRL9.
!                    Quantities to be interpolated (SL interpolations);
!                    see routine LACDYN for detailed comments
!                    (they have the same name in LACDYN).
!        PDBBCL9   : (dgw_s/dt)/pressure depth to be interpolated at O.
!        PDPHIL9   : (p/mRT) to be interpolated at O.
!        PGWSL9    : (gw_s) to be interpolated at O(L).
!        PUSIC     : SI term for U-wind equation.
!        PVSIC     : SI term for V-wind equation.
!        PTSIC     : SI term for temperature equation.
!        PSPSIC    : SI term for continuity equation.
!        PSPDSIC   : SI term for "P" equation.
!        PVWVSIC   : SI term for "vwv" equation.
!        PVWVTOPSIC: SI term for "vwv" equation (top).
!        PURL      : U-component of the wind used for the
!                    research of the medium and origin points.
!                    (to be used at the arrival point)
!        PVRL      : V-component of the wind used for the
!                    research of the medium and origin points.
!                    (to be used at the arrival point)
!        PWRL      : etadot-component of the wind used for the
!                    research of the medium and origin points.
!                    (to be used at the arrival point)
!        PDBBCT1   : (dgw_s/dt)/(pressure depth)_L at F.
!        PDPHIT1   : (p/mRT)_L at F.
!        PD3Y0     : term 'Y' at t.
!        PB1_DEF0  : Rescaled horizontal deformation of the flow
!                    evaluated at instant "t",
!                    to be interpolated at the origin point.
!                    Used by SLHD scheme.
!        PB2_DEF0  : cf. PB1_DEF0 but evaluated at the final point F.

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
!      Modified 2003-03-16 M.Hamrud - Revised data flow (GFL)
!      Modified 2003-07-17 C. Fischer - psvdauxt0* come from pgmv
!      Modified 2003-08-25 F. Vana - SL diffusion
!      Modified 2003-08 P. Smolikova : option LRDBBC
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * INPUT:
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTGLO 
LOGICAL           ,INTENT(IN)    :: LDLNHSITER 
LOGICAL           ,INTENT(IN)    :: LDLADNMI 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDT 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDL(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCORI(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCORIC(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGOMVRL(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGOMVRM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRATATX(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRATATH(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROG(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGL(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGLL(NPROMNH) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGMM(NPROMNH) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGLM(NPROMNH) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV(NPROMA,NFLEVG,NDIMGMV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVS(NPROMA,NDIMGMVS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFL(NPROMA,NFLEVG,YGFL%NDIM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PZSPT0L(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PZSPT0M(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRE0(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRE0F(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDELP0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLNPR0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALPH0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLHU0(NPROMNH,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLHV0(NPROMNH,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PHI0(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PHIF0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCP0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PR0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAP0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRRED0(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRTR0(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEVEL0(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVVEL0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSDVBC0(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKENE0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRTL(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRTM(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGPHL(NPROMNH,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGPHM(NPROMNH,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGRAWL(NPROMNH,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGRAWM(NPROMNH,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PE3Y(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PERR(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEGHL(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEGHM(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCRSSA0F(NPROMVC,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCASRS0F(NPROMVC,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCASRS0H(NPROMVC,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCW0F(NPROMVC,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PZZSPT9L(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PZZSPT9M(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRE9F(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLNPR9(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLHU9(NPROMNH,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLHV9(NPROMNH,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCRSSA9F(NPROMVC,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PITM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSOL(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQSOL(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUL9(NPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVL9(NPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTL9(NPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLL9(NPROMA,NFLSA:NFLEN,YGFL%NUMFLDS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLSPL9(NPROMA,NFLSA:NFLEN,YGFL%NDIM_SPL) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCL9(NPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVWVL9(NPROMNH,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSVDAUXL9(NPROMNH,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDL9(NPROMNH,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUL0(NPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVL0(NPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTL0(NPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PX9(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVWVL0(NPROMNH,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDL0(NPROMNH,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PYL9(NPROMNH,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCUL9(NPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCVL9(NPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCTL9(NPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCSPDL9(NPROMNH,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCSVDL9(NPROMNH,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCSPL9(NPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PULP9(NPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVLP9(NPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTLP9(NPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLLP9(NPROMA,NFLSA:NFLEN,YGFL%NUMFLDS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVCRSSAL9(NPROMVC,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVT1(NPROMA,NFLEVG,YT1%NDIM) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVT1S(NPROMA,YT1%NDIMS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLT1(NPROMA,NFLEVG,YGFL%NDIM1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSVDAUXT1(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PYT1(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCUT1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCVT1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCTT1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCSPDT1(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCSVDT1(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCSPT1(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB2VCVWEI(NPROMVC,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCUNLT99(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCVNLT99(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCTNLT99(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCSPDNLT99(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCVWVNLT99(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCVWVTOPNLT99(NPROMNH_GWADV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCSPNLT99(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PURL0(NPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVRL0(NPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PWRL0(NPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PURL9(NPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVRL9(NPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDBBCL9(NPROMNH,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDPHIL9(NPROMNH,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGWSL9(NPROMNH) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUSIC(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVSIC(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTSIC(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPSIC(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPDSIC(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVWVSIC(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVWVTOPSIC(NPROMNH_GWADV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PURL(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVRL(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PWRL(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDBBCT1(NPROMNH) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDPHIT1(NPROMNH) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PD3Y0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PB1_DEF0(NPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PB2_DEF0(NPROMA,NFLEVG) 
CHARACTER(LEN=7)  ,INTENT(IN)    :: CDLOCK 
! * geographical quantities.
! * t quantities.
! * t-dt quantities.
! * surface quantities.
! * INPUT/OUTPUT:
! * content of buffer "SLB1" for SL interpolations.
! * content of buffer "SLB2".
! * OUTPUT:
! * content of buffer "SLB1" for SL interpolations.
! * content of buffer "SLB2".
! * other quantities.
! * INPUT-TEST:
!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IBLK
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "cpdyn.intfb.h"
#include "gnhdyn.intfb.h"
#include "gnhsim.intfb.h"
#include "lacdyn.intfb.h"
#include "vdiflcz.intfb.h"

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (LHOOK) CALL DR_HOOK('CPG_DYN',0,ZHOOK_HANDLE)
IF(CDLOCK /= 'CPG_DYN') CALL ABOR1('CPG_DYN: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

IF(LDLNHSITER.AND.(LPC_OLD.AND.LNHDYN)) THEN

!*       1.    NHS iteration: corrective step.
!              -------------------------------

  CALL GNHSIM(KST,KEND,&
   & POROGL,POROGM,&
   & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),&
   & PGMV(1,1,YT0%MSPD),PGMV(1,1,YT0%MSVD),&
   & PRE0F,PLHU0,PLHV0,PLNPR0,&
   & PE3Y,PERR,PEGHL,PEGHM,&
   & PGMVT1(1,1,YT1%MSPD))  

ELSEIF(LSLAG) THEN

!*       2.    Semi-lagrangian scheme
!              ----------------------

!*       2.1   Semi-lagrangian dynamics (not lagged part).

  CALL LACDYN(LDLNHSITER,CDCONF,&
   & KST,KEND,PDT,&
   & PVCRSSA9F,&
   & PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),PGMV(1,1,YT9%MT),PRE9F,&
   & PGMV(1,1,YT9%MSVD),PGMV(1,1,YT9%MSVDAUX),PGMV(1,1,YT9%MSPD),&
   & PGMV(1,1,YT9%MDIV),PGMVS(1,YT9%MSP),PGMV(1,1,YT9%MTL),&
   & PGMV(1,1,YT9%MTM),PGMV(1,1,YT9%MSPDL),PGMV(1,1,YT9%MSPDM),&
   & PZZSPT9L,PZZSPT9M,&
   & PLHU9,PLHV9,&
   & PVCRSSA0F,PVCASRS0F,PVCASRS0H,PVCW0F,&
   & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),PGFL,&
   & PGMV(1,1,YT0%MSVD),PGMV(1,1,YAUX%MSVDAUX),PGMV(1,1,YT0%MSPD),&
   & PGMVS(1,YT0%MSP),&
   & PGMV(1,1,YT0%MUL),PGMV(1,1,YT0%MVL),PGMV(1,1,YT0%MTL),&
   & PGMV(1,1,YT0%MSPDL),PZSPT0L,&
   & PGMV(1,1,YT0%MDIV),PGMV(1,1,YT0%MVOR),PGMV(1,1,YT0%MTM),&
   & PGMV(1,1,YT0%MSPDM),PZSPT0M,&
   & PRE0,PRE0F,PLHU0,PLHV0,&
   & PKAP0,&
   & PLNPR0,PLNPR9,PALPH0,PRRED0,PRTR0,&
   & PRDELP0,PEVEL0,PVVEL0,PSDVBC0,PSGRTL,PSGRTM,&
   & PGPHL,PGPHM,PGRAWL,PGRAWM,&
   & PGM,PGNORDL,PGNORDM,PRCORI,PRCORIC,PGOMVRL,PGOMVRM,&
   & PRATATX,PRATATH,POROG,POROGL,POROGM,&
   & POROGLL,POROGMM,POROGLM,&
   & PGMV(1,1,YT9%MEDOT),PGMV(1,1,YT9%MVCASRS),&
   & PGMV(1,1,YT9%MUNL),PGMV(1,1,YT9%MVNL),&
   & PGMV(1,1,YT9%MTNL),PGMV(1,1,YT9%MSPNL),&
   & PGMV(1,1,YT9%MVWVNL),PGMVS(1,YT9%MVWVTOPNL),PGMV(1,1,YT9%MSPDNL),&
   & PGMV(1,1,YT9%MYNL),PGMV(1,1,YT9%MNHX),&
   & PGMVS(1,YT9%MDBBC),PGMV(1,1,YT9%MDPHI),PGMVS(1,YT9%MGWS),&
   & PGMV(1,1,YT9%MCDBBC),PGMVS(1,YT9%MCDPHI),&
   !---- iterative scheme , (jv, 03/2002 ) ---
   & PGMV(1,1,YT9%MCUNL), PGMV(1,1,YT9%MCVNL) , PGMV(1,1,YT9%MCTNL),&
   & PGMV(1,1,YT9%MCSPDNL) ,PGMV(1,1,YT9%MCVWVNL),PGMVS(1,YT9%MCVWVTOPNL),&
   & PGMV(1,1,YT9%MCSVDAUX) ,PGMV(1,1,YT9%MCSPNL),&
   & PCUNLT99, PCVNLT99, PCTNLT99,&
   & PCSPDNLT99,PCVWVNLT99,PCVWVTOPNLT99,PCSPNLT99,&
   !------------------------------------------
   & PVCRSSAL9,&
   & PUL9,PVL9,PTL9,PGFLL9,PGFLSPL9,PCL9,&
   & PVWVL9,PSVDAUXL9,PSPDL9,&
   & PUL0,PVL0,PTL0,PX9,&
   & PVWVL0,PSPDL0,PYL9,&
   !---- PC_NOTR iterative scheme , (jv, 03/2002 ) ---
   & PCUL9  ,PCVL9  ,PCTL9,&
   & PCSPDL9,PCSVDL9,PCSPL9,&
   !--------------------------------------------------
   & PULP9,PVLP9,PTLP9,PGFLLP9,&
   & PGMVT1(1,1,YT1%MU),PGMVT1(1,1,YT1%MV),PGMVT1(1,1,YT1%MT),&
   & PGMVT1S(1,YT1%MSP),&
   & PGMVT1(1,1,YT1%MSVD),PGMVT1S(1,YT1%MVWVTOP),&
   & PSVDAUXT1,PGMVT1(1,1,YT1%MSPD),PYT1,&
   !---- PC_NOTR iterative scheme , (jv, 03/2002 ) ---
   & PCUT1 , PCVT1 , PCTT1,&
   & PCSPDT1, PCSVDT1, PCSPT1,&
   !--------------------------------------------------
   & PB2VCVWEI,&
   & PURL0,PVRL0,PWRL0,PURL9,PVRL9,&
   & PUSIC,PVSIC,PTSIC,PVWVSIC,PVWVTOPSIC,PSPDSIC,PSPSIC,&
   & PURL,PVRL,PWRL,&
   & PDBBCL9,PDPHIL9,PGWSL9,PDBBCT1,PDPHIT1,&
   !--------------------------------------------------
   & PB1_DEF0,PB2_DEF0,&
   & 'LACDYN')  

!*       2.2   Simple physics.

  IF ((.NOT.LDLADNMI).AND.(.NOT.(LMPHYS.OR.LEPHYS)).AND.LSPHLC) THEN
    IF (LTWOTL) THEN
      CALL VDIFLCZ (KST,KEND,NPROMA,NFLEVG,&
       & PDT,&
       & PITM,&
       & PHI0,PHIF0,PCP0,PR0,PRDELP0,&
       & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),PRE0,&
       & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),&
       & PGMVT1(1,1,YT1%MU),PGMVT1(1,1,YT1%MV),PGMVT1(1,1,YT1%MT))  
    ELSE
      CALL VDIFLCZ (KST,KEND,NPROMA,NFLEVG,&
       & PDT,&
       & PITM,&
       & PHI0,PHIF0,PCP0,PR0,PRDELP0,&
       & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),PRE0,&
       & PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),PGMV(1,1,YT9%MT),&
       & PGMVT1(1,1,YT1%MU),PGMVT1(1,1,YT1%MV),PGMVT1(1,1,YT1%MT))  
    ENDIF
  ENDIF

!*       2.3   Stores some variables for AD/TL.

  IF (LTRAJSAVE_SLAG .AND. NTRSLTYPE==2) THEN
    IBLK=(KSTGLO-1)/NPROMA+1
    CALL STORE_TRAJ_SLAG(&
     & PUL9(1,1),PVL9(1,1),PTL9(1,1),PGFLL9, &
     & PCL9(1,1),&
     & PUL0(1,1),PVL0(1,1),PTL0(1,1),&
     & PGMVT1(1,1,YT1%MU),PGMVT1(1,1,YT1%MV),&
     & PURL0(1,1),PVRL0(1,1),PWRL0(1,1),&
     & PURL,PVRL,PWRL,PX9,&
     & NSTEP,IBLK,KST,KEND)  
  ENDIF

ELSE

!*       3.    Eulerian scheme.
!              ----------------

  IF(LNHDYN) THEN

!*       3.1   Eulerian NH dynamics (not lagged part).

    CALL GNHDYN(CDCONF,&
     & NPROMA,KST,KEND,PDT,&
     & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),&
     & PGFL,&
     & PGMV(1,1,YT0%MVOR),PGMV(1,1,YT0%MDIV),&
     & PTSOL,PQSOL,&
     & PGMV(1,1,YT0%MUL),PGMV(1,1,YT0%MVL),PGMV(1,1,YT0%MTL),&
     & PZSPT0L,POROGL,POROGM,&
     & PGMV(1,1,YT0%MTM),PZSPT0M,POROGLL,POROGMM,POROGLM,&
     & PGMV(1,1,YT0%MSPD),PGMV(1,1,YT0%MSVD),PGMV(1,1,YAUX%MSVDAUX),&
     & PRRED0,PLHU0,PLHV0,&
     & PGMV(1,1,YT0%MSPDL),PGMV(1,1,YT0%MSPDM),&
     & PGMV(1,1,YT0%MSVDL),PGMV(1,1,YT0%MSVDM),&
     & PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),&
     & PGMV(1,1,YT9%MDIV),PGMV(1,1,YT9%MT),PRE9F,&
     & PGMV(1,1,YT9%MSPD),PGMV(1,1,YT9%MSVD),&
     & PGMV(1,1,YT9%MSVDAUX),PLHU9,PLHV9,&
     & PGMV(1,1,YT9%MTL),PZZSPT9L,&
     & PGMV(1,1,YT9%MSPDL),PGMV(1,1,YT9%MTM),PZZSPT9M,&
     & PGMV(1,1,YT9%MSPDM),&
     & PRCORI,PGM,PRATATH,PRATATX,PSDVBC0,PKENE0,PEVEL0,PVVEL0,&
     & PSGRTL,PSGRTM,PGPHL,PGPHM,PGRAWL,PGRAWM,&
     & PRE0,PRE0F,PRDELP0,PLNPR0,PLNPR9,PALPH0,&
     & PRTR0,PKAP0,&
     & PGMVT1(1,1,YT1%MU),PGMVT1(1,1,YT1%MV),PGMVT1(1,1,YT1%MT),&
     & PGFLT1,&
     & PGMVT1(1,1,YT1%MSPD),PGMVT1(1,1,YT1%MSVD),PSVDAUXT1,PGMVT1S(1,YT1%MSP),&
     & PD3Y0,&
     & PUSIC,PVSIC,PTSIC,PSPSIC,PSPDSIC,PVWVSIC,&
     & 'GNHDYN')  
  ELSE

!*       3.2   Eulerian hydrostatic dynamics (not lagged part).

    CALL CPDYN(CDCONF,&
     & LVERCOR,&
     & NPROMVC,KST,KEND,PDT,&
     & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),&
     & PGMV(1,1,YT0%MVOR),PGMV(1,1,YT0%MDIV),PTSOL,PQSOL,&
     & PGMV(1,1,YT0%MUL),PGMV(1,1,YT0%MVL),&
     & PGMV(1,1,YT0%MTL),PGMV(1,1,YT0%MTM),PZSPT0L,PZSPT0M,&
     & PGFL,&
     & PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),&
     & PGMV(1,1,YT9%MDIV),PGMV(1,1,YT9%MTL),PGMV(1,1,YT9%MTM),&
     & PZZSPT9L,PZZSPT9M,&
     & PGNORDL,PGNORDM,&
     & PRCORI,PRCORIC,PGM,PRATATH,PRATATX,&
     & PSDVBC0,PKENE0,PEVEL0,PVVEL0,PSGRTL,PSGRTM,&
     & PVCASRS0F,PVCASRS0H,PVCW0F,&
     & PRE0,PRDELP0,PKAP0,&
     & PGMVT1(1,1,YT1%MU),PGMVT1(1,1,YT1%MV),PGMVT1(1,1,YT1%MT),&
     & PGMVT1S(1,YT1%MSP),PGFLT1,&
     & PUSIC,PVSIC,PTSIC,PSPSIC,&
     & 'CPDYN')  
  ENDIF

!*       3.3   Simple physics.

  IF ((.NOT.LDLADNMI).AND.(.NOT.(LMPHYS.OR.LEPHYS)).AND.LSPHLC) THEN
    CALL VDIFLCZ (KST,KEND,NPROMA,NFLEVG,&
     & PDT,&
     & PITM,&
     & PHI0,PHIF0,PCP0,PR0,PRDELP0,&
     & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),PRE0,&
     & PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),PGMV(1,1,YT9%MT),&
     & PGMVT1(1,1,YT1%MU),PGMVT1(1,1,YT1%MV),PGMVT1(1,1,YT1%MT))  
  ENDIF

ENDIF
IF (LHOOK) CALL DR_HOOK('CPG_DYN',1,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

END SUBROUTINE CPG_DYN
