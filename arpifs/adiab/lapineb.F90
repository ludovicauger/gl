SUBROUTINE LAPINEB( &
 ! --- INPUT ------------------------------------------------------------------
 & CDCONF,&
 & KSTART,KPROF,KASLB1,KPROMA,KPROMVC,KPROMNH_GWADV,KFLDN,KFLDX,&
 & LDSLPHY,&
 & PCOLON,PSILON,PGM,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PGNORDL,PGNORDM,POMVRL,POMVRM,PINDX,PINDY,&
 & POROGL_RE,POROGM_RE,&
 & KL0,KLH0,PDLO,&
 & PDLAT,PCLA,KLEV,PDVER,PVINTW,PVINTWS,&
 & PVDERW,PHVW,&
 & KL0H,PDLOH,PDLATH,PCLAH,PDVERH,PVINTWH,&
 & PB2VCVWEI,&
 & PURL9,PVRL9,&
 & PX9,&
 & PUL9,PVL9,PTL9,PGFLL9 ,PGFLSPL9,&
 & PCL9,PVWVL9,PSVDAUXL9,PSPDL9,PYL9,&
 !-------- PC_NOTR arrays (jv, 03/2002) ---
 & PCUL9  ,PCVL9  ,PCTL9,&
 & PCSPDL9,PCVWVL9,PCSPL9,&
 !-----------------------------------------
 & PVCRSSAL9,&
 & PB1_DEF0,PB2_DEF0,&
 & PUL0,PVL0,PTL0,PVWVL0,PSPDL0,&
 & PULP9,PVLP9,PTLP9,PGFLLP9,&
 & PUF,PVF,&
 & PVWVTOPT1,PCVWVTOPT1,PVWVTOPSI,&
 & POUT,&
 & PDBBCL9,PDPHIL9,PGWSL9,PDBBCT1,PDPHIT1,&
 ! --- INPUT/OUTPUT -----------------------------------------------------------
 & KVSEPC,KVSEPL,&
 & PCOSCO,PSINCO,PSINLA,PCOPHI,&
 & PUT1,PVT1,PTT1,PGFLT1,&
 & PVWVT1,PSVDAUXT1,PSPDT1,PSPT1,PYT1,&
 !-------- PC_NOTR arrays (jv, 03/2002) ---
 & PCUT1  ,PCVT1  ,PCTT1,&
 & PCSPDT1,PCVWVT1,PCSPT1,&
 !-----------------------------------------
 & PVWVSI,&
 ! --- OUTPUT -----------------------------------------------------------------
 & PQX,PQY,&
 & PUP9,PVP9,PTP9,PGFLP9,&
 ! --- INPUT-TEST -------------------------------------------------------------
 & CDLOCK)  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NDGUNG   ,NDGUXG   ,NDLUNG   ,NDLUXG   ,&
 & NFLEVG  
USE YOMCT0   , ONLY : LNHDYN   ,LRPLANE   ,LVERCOR  ,LPC_OLD, &
 & LPC_NOTR   
USE YOMDYNA  , ONLY : LGWADV   ,LRDBBC    ,NVDVAR   ,LSLHD
USE YOMDYN   , ONLY : NVLAG    ,NWLAG     ,NTLAG    ,NSPDLAG  ,NSVDLAG  ,&
 & LADVFW   ,LADVF    ,&
 & LQMW     ,LQMHW    ,LQMT     ,LQMHT    ,LQMP     ,&
 & LQMHP    ,&
 & LQMPD    ,LQMHPD   ,LQMVD    ,LQMHVD   ,&
 & L2TLFF   ,RW2TLFF  ,SIDPHI   ,NSITER   ,NCURRENT_ITER  
USE YOMCST   , ONLY : RPI      ,ROMEGA   ,RA
USE YOMGEM   , ONLY :     VDELB    ,VRDETAH  ,&
 & NSTTYP   ,RMUCEN   ,RLOCEN   ,RSTRET   ,&
 & RC2P1    ,RC2M1    ,VBH      ,VAH      ,VC  
USE YEMGEO   , ONLY : EDELX    ,EDELY
USE YOMRIP   , ONLY : RTDT
USE YOMCVER  , ONLY : LVERTFE
USE YOEPHY   , ONLY : LEPHYS   ,LAGPHY
USE YOMPHY   , ONLY : LMPHYS
USE YOMSEP   , ONLY : LFINDVSEP
USE YOM_YGFL , ONLY : YGFL     ,YGFLC
#ifdef DOC
!**** *LAPINEB* - semi-LAgrangian scheme(Interpolation):
!                Interface subroutine for interpolations and lagrangian
!                trends. (Programme INterface d'Ensemble).

!     Purpose.
!     --------
!       Grid point calculations in dynamics.

!       Does the interpolations at the origin point O of the SL-trajectory.
!       Then adds the interpolated quantities of the RHS of equations to
!       yield a provisional value for X(t+dt) for each prognostic variable X.

!       Restriction of use:
!        - options LPC... in predictor-corrector: only LPC_OLD is currently
!          coded for LGWADV=true.
!        - routine GNHGW2SVD for option LGWADV=true: valid only for NVDVAR=0;
!          LGWADV=true+NVDVAR>0 is currently not coded.

!       Abbreviation "vwv" stands for "vertical wind variable".

!**   Interface.
!     ----------
!        *CALL* *LAPINEB(.....)

!        Explicit arguments :
!        --------------------
!        INPUT:
!          CDCONF      - configuration of work
!          KSTART      - first element of arrays where
!                        computations are performed.
!          KPROF       - depth of work.
!          KASLB1      - horizontal dimension for semi-Lagrangian buffer.
!          KPROMA      - horizontal dimension.
!          KPROMVC     - horizontal dim. for arrays used only if "lvercor=T".
!          KPROMNH_GWADV - equal to KPROMA for arrays used only if lgwadv=T.
!          KFLDN       - number of the first field for semi-lag variables.
!          KFLDX       - number of the last field for semi-lag variables.
!          LDSLPHY     - split physics in semi lagrangian mode.
!          PCOLON      - cos(computational sphere longitude).
!          PSILON      - sin(computational sphere longitude).
!          PGM         - mapping factor.
!          PGEMU       - sin(geographical latitude).
!          PGSQM2      - cos(geographical latitude).
!          PGECLO      - cos(geographical longitude).
!          PGESLO      - sin(geographical longitude).
!          PGNORDL     - zonal component of the vector directed towards the
!                        true North pole.
!          PGNORDM     - meridian component of the vector directed towards the
!                        true North pole.
!          POMVRL      - zonal component of "2 Omega vec a k".
!          POMVRM      - meridian component of "2 Omega vec a k".
!          PINDX       - x coordinate on the plane.
!          PINDY       - y coordinate on the plane.
!          POROGL_RE   - zonal component of vnabla'(orography).
!          POROGM_RE   - meridian component of vnabla'(orography).
!          KL0         - index of the four western points
!                        of the 16 points interpolation grid.
!          KLH0        - second value of index of the four western points
!                        of the 16 points interpolation grid if needed.
!          PDLO        - weights (distances) for horizontal interpolation
!                        on a same longitude.
!          PDLAT       - weight (distance) for horizontal interpolation
!                        on a same latitude.
!          PCLA        - weights (distances) for horizontal cubic interpolation
!                        on a same latitude.
!          KLEV        - lower level of the vertical interpolation
!                        grid needed for vertical interpolations.
!          PDVER       - weights (distances) for vertical linear interpolation
!                        on a same vertical.
!          PVINTW      - Vertical cubic interpolation weights.
!          PVINTWS     - Vertical spline interpolation weights.
!          PVDERW      - weights to compute vertical derivatives necessary for
!                        Hermite cubic vertical interpolation.
!          PHVW        - Hermite vertical cubic interpolation weights.
!          KL0H,PDLOH,PDLATH,PCLAH,PDVERH,PVINTWH:
!                      - The same as KL0,PDLO,PDLAT,PCLA,PDVER,PVINTW
!                        but for half-level quantities.
!          PB2VCVWEI   - weight for vertical integrals, at "t", on layers.
!          PURL9       - U-component of "(a/rs)*wind", to be interpolated at O
!                        if L2TLFF=.T. and not lagged physics.
!          PVRL9       - V-component of "(a/rs)*wind", to be interpolated at O
!                        if L2TLFF=.T. and not lagged physics.
!          PX9         - 2D quantity to interpolate at O in continuity eqn.
!          PUL9        - Quantity to interpolate at O in U-wind eqn.
!          PVL9        - Quantity to interpolate at O in V-wind eqn.
!          PTL9        - Quantity to interpolate at O in temperature eqn.
!          PGFLL9      - Quantity to interpolate at O in 
!                         unified_treatment grid-point fields
!          PGFLSPL9    - Its spline representation.
!          PCL9        - 3D quantity to interpolate at O in continuity eqn.
!          PVWVL9      - 3D quantity to interpolate at O in "vwv" equation.
!          PSVDAUXL9   - 3D quantity to interpolate at O in auxiliary
!                        vert.div. equation (if NVDVAR=4).
!          PSPDL9      - 3D quantity to interpolate at O in press.dep. eqn.
!          PYL9        - 3D quantity to interpolate at O in the Y-term.
!          PC[X]L9     - 3D quantity to interpolate at O in PC_NOTR scheme
!          PVCRSSAL9   - "rs/a" to interpolate at O.
!          PB1_DEF0    - Rescaled horizontal deformation of the flow
!                        evaluated at instant "t",
!                        to be interpolated at the origin point.
!                        Used by SLHD scheme.
!          PB2_DEF0    - cf. PB1_DEF0 but evaluated at the final point F.
!          PUL0        - Second quantity to interpolate at O
!                        (if NWLAG=3) in the U-wind equation.
!          PVL0        - Second quantity to interpolate at O
!                        (if NWLAG=3) in the V-wind equation.
!          PTL0        - Second quantity to interpolate at O
!                        in the temperature equation (if NTLAG=3).
!          PVWVL0      - Second quantity to interpolate at O in "vwv" eqn.
!                        if NSVDLAG=3.
!          PSPDL0      - Second quantity to interpolate at O in "P-hat" eqn.
!                        if NSPDLAG=3.
!          PULP9       - additional quantity in U-wind eqn for split physics
!                        to be interpolated at O (if LDSLPHY=.T. only).
!          PVLP9       - additional quantity in V-wind eqn for split physics
!                        to be interpolated at O (if LDSLPHY=.T. only).
!          PTLP9       - additional quantity in T eqn for split physics
!                        to be interpolated at O (if LDSLPHY=.T. only).
!          PGFLLP9     - additional quantity in unified_treatment grid-point fields
!                        to be interpolated at O (if LDSLPHY=.T. only).
!          PUF         - U-comp of "(a/rs)*wind" at the medium point necessary
!                        to find the positions of the medium and origin points,
!                        in a local repere linked to computational sphere.
!                        Used in this routine for l2tlff=T.
!          PVF         - V-comp of "(a/rs)*wind" at the medium point necessary
!                        to find the positions of the medium and origin points,
!                        in a local repere linked to computational sphere.
!                        Used in this routine for l2tlff=T.
!          PVWVTOPT1   - t+dt "vwv" (top).
!          PVWVTOPSI   - the same as PVWVSI (see below) for top value.
!          POUT        - in ARPEGE, always zero.
!                        in ALADIN, =1 if O is out of the C+I zone, zero elsewhere.
!          PDBBCL9     - (dgw_s/dt)/pressure depth (3D) to interpolate at O.
!          PDPHIL9     - (p/mRT) (3D) to interpolate at O.
!          PGWSL9      - 2D quantity (gw_s) to interpolate at O(L).
!          PDBBCT1     - (dgw_s/dt)/(pressure depth)_L at F.
!          PDPHIT1     - (p/mRT)_L at F.

!        INPUT/OUTPUT:
!          KVSEPC      - vertical separation (used in SL adjoint, cubic interp.)
!          KVSEPL      - vertical separation (used in SL adjoint, linear interp)
!          PCOSCO      - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                        of the interpolation point (geographical longitude
!                        and latitude).
!                        ! if LRPLANE: x - coordinate (fractional system).
!          PSINCO      - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                        of the interpolation point (geographical longitude
!                        and latitude).
!                        ! if LRPLANE: y - coordinate (fractional system).
!          PSINLA      - sine of the interpolation point geographical latitude.
!          PCOPHI      - cosine of the geographical angle between the
!                        interpolation point and the grid-point.
!          PUT1        - t+dt U-wind.
!          PVT1        - t+dt V-wind.
!          PTT1        - t+dt temperature.
!          PGFLT1      - t+dt unified_treatment grid-point fields
!          PVWVT1      - t+dt "vwv".
!          PSVDAUXT1   - t+dt auxiliary vert.divergence (if NVDVAR=4).
!          PSPDT1      - t+dt pressure departure.
!          PSPT1       - t+dt ground pressure term ln(prehyds).
!          PYT1        - t+dt Y-term for the s.-i. n.-h. iterations.
!          PC[X]T1     - t+dt term for iterative scheme PC_NOTR
!          PVWVSI      - modified only if lgwadv=true; as input (resp. output)
!                        SI term for "gw" (resp. "d-hat") equation.

!        OUTPUT:
!          PQX         - first element of the wind displacement matrix (pt O).
!          PQY         - second element of the wind displacement matrix (pt O).
!          PUP9        - Interpolated quantity at O in U-wind eqn
!                        for split physics (if LDSLPHY=.T. only).
!          PVP9        - Interpolated quantity at O in V-wind eqn
!                        for split physics (if LDSLPHY=.T. only).
!          PTP9        - Interpolated quantity at O in T eqn
!                        for split physics (if LDSLPHY=.T. only).
!          PGFLP9      - Interpolated quantity at O in unified_treatment grid-point fields
!                        for split physics (if LDSLPHY=.T. only).

!        INPUT-TEST:
!          CDLOCK      - contains the name of the current subroutine;
!                        is used to check the number of dummy arguments.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!      LAINOR    - Computes the origin point coordinates then
!                  interpolations at this point (full-layer quantities).
!      LAINORH   - The same as LAINOR but for half-layer quantities.
!      LACONE    - Analytical computation of 2*Omega*Vec*ak if LADVF=.T.
!      LARCHE
!      Some GP.. routines to compute "rs/a"(t+dt).
!      GNHGW2SVD - converts "gw" -> "d-hat"
!      Called by CALL_SL.

!     Reference.
!     ----------
!        ARPEGE documentation about semi-Lagrangian scheme.

!     Author.
!     -------
!        K. YESSAD after the subroutine CPLGDY2 written by
!        Maurice IMBARD   METEO FRANCE/EERM/CRMD

!     Modifications.
!     --------------
!        Original : JUNE 1991.
!        Modifications:
!        K. YESSAD (METEO-FRANCE CNRM/GMAP).  22/11/1991.
!        K. YESSAD: FEBRUARY 1992.
!        K. YESSAD: MAY 1992.
!        M. HORTAL (ECMWF) and K. YESSAD (CNRM/GMAP): 04/11/1992.
!        K. YESSAD: DECEMBER 1992 (non interpolating vertical scheme and
!                   some cleaning, introduction of a decentering factor
!                   in semi-implicit terms and terms averaged along the
!                   semi-lagrangian trajectory).
!        K. YESSAD: MARCH 1993 (non interpolating vertical scheme
!                   with exact residual advections, LVADRES=.T.).
!        Modified 93-12-14 by K. YESSAD: interpolations at medium point for
!                                      semi-lagrangian temperature equation.
!        M.HAMRUD: 94-01-31 Memory savings (use of "work-space")
!        Modified 94-03-23 by M. Hortal: interpolations at medium point for
!                                      semi-lagrangian momentum equations.
!        Modified 94-10-17 M. Tolstykh: CUD interpolation, variable decentering
!        K. YESSAD (JAN 1995):
!             - Introduction of array RCUDWM for optimisations of CUD-5
!               meridian derivatives.
!             - Constant part of decentering factor becomes VESLA for
!               explicit terms and vertical residual advections.
!        R. BUBNOVA (22 JAN 1995):
!             - Plane geometry, after developments of Martin Janousek.
!        K. YESSAD (AUGUST 1995):
!             - Accurate two-time level SL scheme (after Tolstykh/Janousek).
!             - Second-order decentering in two-time level SL scheme.
!             - DO loops updated according to F90 norms.
!        K. YESSAD (MARCH 1996):
!             - New option LCORAN=.T. (analytical computation of 2*Omega*Vec*r).
!        Modified 96-03 by A. Untch : grid-point prognostic ozone (EC)
!        Modified 96-04-17 by C. Temperton:
!             - Refined treatment of Coriolis term in 2TL scheme
!        Modified by K. YESSAD (AUGUST 1996):
!             - Hermite cubic vertical interpolations for passive scalars.
!               Not yet coded for plane geometry.
!               Not yet coded for CUD-5 scheme.
!             - Removal of variable uncentering.
!        Modified 96-10-23 by C. Temperton / M. Hortal:
!             - Analytic treatment of Coriolis term in 2TL scheme for
!               option L2TLFF=T.
!        Modified 97-05-19 by C. Temperton: LCUTRA option added      
!               (only used for 2D model)
!        Modified by K. YESSAD (MAY 1998): adaptation of L2TLFF to LAGPHY=.F..
!        Modified July 1998 by K. YESSAD: cleaning
!             - removal of options NODEC=2, L2TLAW=T, L2TLAT=T
!             - VESLA is replaced by VESL.
!             - removal of useless dummy arguments.
!             - complete declaration of dummy arguments.
!             - correction of false comments.
!             - replace NDGSA,NDGEN by NDGSAG,NDGENG
!             - adaptation of L2TLFF to NSTTYP=2 (correction of residual bugs).
!             - LRPLANE version of L2TLFF.
!        Modified 98-05-27 by E. Holm: Order of ozone changed in call
!               and in calls to LARMES and LAINOR.
!        Modified 98-09-01 by N. Wedi, added parameters for SL-physics
!        Modified 98-12-02 by K. YESSAD: new option LRADVTORO.
!        Modified 98-12-18 by K. YESSAD and I. GOSPODINOV: option LELTRA.
!        Modified 99-11-16 by C. Temperton: added LLADJO in call to LAINOR;
!                                           allowed LSLAG+LSPO3.
!        Modified 99-03-31 by P. SMOLIKOVA: option LRDAORG (double averaging).
!        Modified 00-02-07 by C. Temperton: removed redundant use of PDP0
!                                           when NVLAG=3 (contained zero!)
!        Modified 00-02-11 by C. Temperton: added KVSEP, LFINDVSEP
!        Modified 00-06-15 by C. Temperton: NVSEP -> NVSEPC,NVSEPL.
!        Modified NOV 1999 by K. YESSAD:
!         - in 'lacudw', compute PDLAT and ILA as in 'lascaw' =>
!           'nrlatx', 'nindlat' and 'rdllat' become useless.
!        K. YESSAD (Nov 1999): cleaning
!         - recode SL3TL like SL2TL and eliminate useless interpolations
!           in continuity equation.
!           Remark: (PX0,PDP0) is now useless but has to be kept to make
!           easier a test of a pure 2D formulation of continuity equation.
!        Modified April 2000 by Malgorzata Szczech:
!         - bug corrections for thermodynamical ozon.
!         - add option "lhvo3" for thermodynamical ozon.
!        Modified August 2000 by Deborah Salmond to split into _traj and _int
!        Modified 00-11-06 by C. Temperton: bugfix for ozone advection.
!        Modified 00-11-23 by C. Temperton: renamed _TRAJ and _INT routines.
!        Modified 01-06-26 by K. YESSAD:
!         - cleanings (remove useless variables),
!           update or correct some comments, especially in the context of the
!           introduction of thin layer hypothesis relaxation ("(a/rs)*winds"
!           are interpolated and no longer winds if lvercor=true).
!         - Relaxation of thin layer hypothesis.
!         - Restore options using Hermite vertical interpolations.
!        Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!        D.Salmond (15-10-01) FULLIMP mods
!        Modified 02-03-08 by K. YESSAD:
!         - Relaxation of thin layer hypothesis for l2tlff=true.
!        J.Vivoda 03-2002 PC schemes for NH dynamics (LPC_XXXX keys)
!        Modified 08-2002 C. Smith : use "w" as prognostic variable in the
!         semi-lag advection of vertical divergence in the NH model.
!        Modified 02-09-30 by P. Smolikova : variable d4 in NH
!        Modified 2003-03-16 M.Hamrud/M.Hortal - Revised data flow (GFL)
!        Modified 03-2003 by J. Vivoda : bugfix for option LGWADV=T.
!        Modified 08-2003 by F. Vana : option LSLHD.
!        Modified 08-2003 by P. Smolikova : option LRDBBC.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * INPUT:
INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMVC 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMNH_GWADV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
LOGICAL           ,INTENT(IN)    :: LDSLPHY 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOLON(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSILON(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEMU(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGSQM2(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGECLO(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGESLO(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POMVRL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POMVRM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PINDX(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PINDY(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGL_RE(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGM_RE(KPROMA) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(KPROMA,NFLEVG,0:3) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLH0(KPROMA,NFLEVG,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO(KPROMA,NFLEVG,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLAT(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLA(KPROMA,NFLEVG,2:4) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDVER(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVINTW(KPROMA,NFLEVG,2:4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVINTWS(KPROMA,NFLEVG,1:4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVDERW(KPROMA,NFLEVG,2,2) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PHVW(KPROMA,NFLEVG,4) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0H(KPROMA,0:NFLEVG,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLOH(KPROMA,0:NFLEVG,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLATH(KPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLAH(KPROMA,0:NFLEVG,2:4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDVERH(KPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVINTWH(KPROMA,0:NFLEVG,2:4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PB2VCVWEI(KPROMVC,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PX9(KASLB1,1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLL9(KASLB1,KFLDN:KFLDX,YGFL%NUMFLDS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLSPL9(KASLB1,KFLDN:KFLDX,YGFL%NDIM_SPL) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVWVL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDAUXL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PYL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCUL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCVL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCTL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCSPDL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCVWVL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCSPL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCRSSAL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PB1_DEF0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PB2_DEF0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVWVL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PULP9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVLP9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTLP9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLLP9(KASLB1,KFLDN:KFLDX,YGFL%NUMFLDS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUF(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVF(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVWVTOPT1(KPROMNH_GWADV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCVWVTOPT1(KPROMNH_GWADV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVWVTOPSI(KPROMNH_GWADV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POUT(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDBBCL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDPHIL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGWSL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDBBCT1(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDPHIT1(KPROMA) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KVSEPC 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KVSEPL 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOSCO(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINCO(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINLA(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOPHI(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT1(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT1(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTT1(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLT1(KPROMA,NFLEVG,YGFL%NDIM1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVWVT1(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSVDAUXT1(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDT1(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT1(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PYT1(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCUT1(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCVT1(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCTT1(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCSPDT1(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCVWVT1(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCSPT1(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVWVSI(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQX(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQY(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUP9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVP9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTP9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGFLP9(KPROMA,NFLEVG,YGFL%NUMFLDS) 
CHARACTER(LEN=7)  ,INTENT(IN)    :: CDLOCK 
! * INPUT/OUTPUT:
! * OUTPUT:
! * INPUT-TEST:
!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IHVIO
INTEGER(KIND=JPIM) :: JLEV
INTEGER(KIND=JPIM) :: JROF
INTEGER(KIND=JPIM) :: JGFL

LOGICAL :: LL2TLFFO
LOGICAL :: LLADJO
LOGICAL :: LLCOMPUTE_OMVAK_O
LOGICAL :: LLNEED_RS1 ! T: rs(t+dt) is needed.
LOGICAL :: LLSLHD

! * interpolated quantities arrays.
REAL(KIND=JPRB) :: ZUT1(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZVT1(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZUZ9(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZVZ9(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSPT1(KPROMA,NFLEVG), ZSPTO(KPROMA,NFLEVG+1)
REAL(KIND=JPRB) :: ZVCRSSA9(KPROMVC,NFLEVG)
! * interpolated quantities arrays for NH:
REAL(KIND=JPRB),ALLOCATABLE :: ZVWV9(:,:), ZSVDAUX9(:,:), ZSPD9(:,:), ZY9(:,:)
! * interpolated quantities arrays for diagnostic BBC in NH:
REAL(KIND=JPRB),ALLOCATABLE :: ZDBBC9(:), ZDPHI9(:), ZGWS9(:)
! * PC_NOTR iterative scheme arrays (jv, 03/2002)
REAL(KIND=JPRB),ALLOCATABLE :: ZCU9  (:,:), ZCV9(:,:)  , ZCT9(:,:)
REAL(KIND=JPRB),ALLOCATABLE :: ZCSPD9(:,:), ZCVWV9(:,:), ZCSP9(:,:)
! * interpolated quantities for physics tendencies:
REAL(KIND=JPRB) ,ALLOCATABLE :: ZUP9(:,:), ZVP9(:,:)
! ZDP9        - Interpolated 2D term at O for continuity equation.
! ZU9         - Interpolated quantity at O in the U-wind eqn.
! ZV9         - Interpolated quantity at O in the V-wind eqn.
! ZT9         - Interpolated quantity at O in the temperature eqn.
! ZGFL9       - Interpolated quantity at O in the
!               unified_treatment grid-point fields
REAL(KIND=JPRB) :: ZDP9(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZU9(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZV9(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZT9(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZGFL9(KPROMA,NFLEVG,YGFL%NUMFLDS)
REAL(KIND=JPRB) :: ZC9(KPROMA,NFLEVG)
! * used in the SLHD scheme:
REAL(KIND=JPRB),ALLOCATABLE :: ZOSC(:,:)

! * t+dt quantities used only if lvercor=.true.:
REAL(KIND=JPRB),ALLOCATABLE :: ZPREHYD1H(:,:)    ! "prehyd" on interlayers.
REAL(KIND=JPRB),ALLOCATABLE :: ZPREHYD1F(:,:)    ! "prehyd" on layers.
REAL(KIND=JPRB),ALLOCATABLE :: ZDELP1(:,:)       ! "delta prehyd" on layers.
REAL(KIND=JPRB),ALLOCATABLE :: ZRDELP1(:,:)      ! "1/(delta prehyd)" on layers.
REAL(KIND=JPRB),ALLOCATABLE :: ZLNPR1(:,:)       ! "delta" on layers.
REAL(KIND=JPRB),ALLOCATABLE :: ZALPH1(:,:)       ! "alpha" on layers.
REAL(KIND=JPRB),ALLOCATABLE :: ZRTGR1(:,:)       ! pressure gradient term on layers.
REAL(KIND=JPRB),ALLOCATABLE :: ZRPRE1(:,:)       ! "1/prehyd" on layers.
REAL(KIND=JPRB),ALLOCATABLE :: ZRPP1(:,:)        ! "1/(prehyd[lbar]*prehyd[lbar-1])".
REAL(KIND=JPRB),ALLOCATABLE :: ZVCRSSA1F(:,:)    ! "rs/a" on layers.
REAL(KIND=JPRB),ALLOCATABLE :: ZVCRSSA1H(:,:)    ! "rs/a" on interlayers.
REAL(KIND=JPRB),ALLOCATABLE :: ZVCASRS1F(:,:)    ! "a/rs" on layers.
REAL(KIND=JPRB),ALLOCATABLE :: ZVCASRS1H(:,:)    ! "a/rs" on interlayers.
! * rssavnabla(orog) used only for NH model with lgwadv=true:
REAL(KIND=JPRB),ALLOCATABLE :: ZOROGL_SR(:)
REAL(KIND=JPRB),ALLOCATABLE :: ZOROGM_SR(:)
! * used only for NH model with lgwadv=true:
REAL(KIND=JPRB),ALLOCATABLE :: ZVWVT1(:,:)
REAL(KIND=JPRB),ALLOCATABLE :: ZSVDT1(:,:)
REAL(KIND=JPRB),ALLOCATABLE :: ZD3Y1(:,:)
! * other quantities (declared in alphabetical order).
REAL(KIND=JPRB) :: ZGMDTX(KPROMA)
REAL(KIND=JPRB) :: ZGMDTY(KPROMA)
REAL(KIND=JPRB) :: ZINEZV(KPROMA)
REAL(KIND=JPRB) :: ZLAT(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZLON(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZVWEI(KPROMA,NFLEVG)          ! weight for vertical integrations.

REAL(KIND=JPRB) :: ZCOPHI
REAL(KIND=JPRB) :: ZDEPI
REAL(KIND=JPRB) :: ZDGUN
REAL(KIND=JPRB) :: ZDGUX
REAL(KIND=JPRB) :: ZDLUN
REAL(KIND=JPRB) :: ZDLUX
REAL(KIND=JPRB) :: ZDSTRET
REAL(KIND=JPRB) :: ZPHI
REAL(KIND=JPRB) :: ZPP
REAL(KIND=JPRB) :: ZPP1
REAL(KIND=JPRB) :: ZPP9
REAL(KIND=JPRB) :: ZQQ
REAL(KIND=JPRB) :: ZQQ1
REAL(KIND=JPRB) :: ZQQ9
REAL(KIND=JPRB) :: ZSINX
REAL(KIND=JPRB) :: ZTXO
REAL(KIND=JPRB) :: ZTYO
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "elarche.intfb.h"
#include "gnhgw2svd.intfb.h"
#include "gppref.intfb.h"
#include "gppreh.intfb.h"
#include "gpvcrs.intfb.h"
#include "gpxyb.intfb.h"
#include "lacone.intfb.h"
#include "lainor.intfb.h"
#include "lainorh.intfb.h"
#include "larche.intfb.h"
#include "larcinb_def.intfb.h"
#include "verint.intfb.h"

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (LHOOK) CALL DR_HOOK('LAPINEB',0,ZHOOK_HANDLE)
IF(CDLOCK /= 'LAPINEB') CALL ABOR1('LAPINEB: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    PRELIMINAR ALLOCATIONS AND INITIALISATIONS:
!              -------------------------------------------

LLNEED_RS1=LVERCOR.AND.(LADVF.OR.LADVFW)

ZDEPI=2.0_JPRB*RPI

ZDSTRET=2.0_JPRB*RSTRET

IF (NSITER==0) THEN
  LLSLHD=LSLHD
ELSEIF ((NSITER>0).AND.(NCURRENT_ITER == NSITER)) THEN
  LLSLHD=LSLHD
ELSE
  LLSLHD=.FALSE.
ENDIF
IF (LLSLHD) ALLOCATE(ZOSC(KPROMA,NFLEVG))

IF(LNHDYN) THEN
  ALLOCATE (ZSPD9(KPROMA,NFLEVG))
  IF (LGWADV) THEN
    ALLOCATE (ZVWV9(KPROMA,0:NFLEVG))
  ELSE
    ALLOCATE (ZVWV9(KPROMA,NFLEVG))
  ENDIF
  IF (NVDVAR == 4) ALLOCATE (ZSVDAUX9(KPROMA,NFLEVG))
  IF (LRDBBC) THEN
    ALLOCATE (ZDBBC9(KPROMA))
    ALLOCATE (ZDPHI9(KPROMA))
    ALLOCATE (ZGWS9(KPROMA))
  ENDIF
ENDIF

IF( LNHDYN.AND.LPC_OLD )THEN
  ALLOCATE (ZY9(KPROMA,NFLEVG))
  ZY9(:,:) = 0.0_JPRB
ELSEIF( LPC_NOTR )THEN
  ALLOCATE (ZCU9  (KPROMA,NFLEVG))
  ZCU9(:,:) = 0.0_JPRB
  ALLOCATE (ZCV9  (KPROMA,NFLEVG))
  ZCV9(:,:) = 0.0_JPRB
  ALLOCATE (ZCT9  (KPROMA,NFLEVG))
  ZCT9(:,:) = 0.0_JPRB
  ALLOCATE (ZCSP9 (KPROMA,NFLEVG))
  ZCSP9(:,:) = 0.0_JPRB
  IF( LNHDYN )THEN
    ALLOCATE (ZCSPD9(KPROMA,NFLEVG))
    ZCSPD9(:,:) = 0.0_JPRB
    IF (LGWADV) THEN
      ALLOCATE (ZCVWV9(KPROMA,0:NFLEVG))
    ELSE
      ALLOCATE (ZCVWV9(KPROMA,NFLEVG))
    ENDIF
    ZCVWV9(:,:) = 0.0_JPRB
  ENDIF
ENDIF

IF( LDSLPHY ) THEN
  ALLOCATE (ZUP9(KPROMA,NFLEVG))
  ALLOCATE (ZVP9(KPROMA,NFLEVG))
  ZUP9(:,:)=0.0_JPRB
  ZVP9(:,:)=0.0_JPRB
ENDIF

IF (LLNEED_RS1) THEN
  ALLOCATE (ZPREHYD1H(KPROMVC,0:NFLEVG))
  ALLOCATE (ZPREHYD1F(KPROMVC,NFLEVG))
  ALLOCATE (ZDELP1(KPROMVC,NFLEVG))
  ALLOCATE (ZRDELP1(KPROMVC,NFLEVG))
  ALLOCATE (ZLNPR1(KPROMVC,NFLEVG))
  ALLOCATE (ZALPH1(KPROMVC,NFLEVG))
  ALLOCATE (ZRTGR1(KPROMVC,NFLEVG))
  ALLOCATE (ZRPRE1(KPROMVC,NFLEVG))
  ALLOCATE (ZRPP1(KPROMVC,NFLEVG))
  ALLOCATE (ZVCRSSA1F(KPROMVC,NFLEVG))
  ALLOCATE (ZVCRSSA1H(KPROMVC,0:NFLEVG))
  ALLOCATE (ZVCASRS1F(KPROMVC,NFLEVG))
  ALLOCATE (ZVCASRS1H(KPROMVC,0:NFLEVG))
ENDIF

IHVIO=0
DO JGFL=1,YGFL%NUMFLDS
  IF(YGFLC(JGFL)%CSLINT == 'LAIHVT    ' .OR. &
     & YGFLC(JGFL)%CSLINT == 'LAIHVTQM  ' .OR. &
     & YGFLC(JGFL)%CSLINT == 'LAIHVTQMH ' ) THEN  
    IHVIO=1
  ENDIF
ENDDO

LL2TLFFO=L2TLFF.AND.(LMPHYS.OR.LEPHYS).AND.(.NOT.LAGPHY)

LLADJO=.FALSE.      ! tells LAINOR it's being called from LAPINE 

IF(LRPLANE) THEN
  ZDLUN=REAL(NDLUNG,JPRB)
  ZDLUX=REAL(NDLUXG,JPRB)
  ZDGUN=REAL(NDGUNG,JPRB)
  ZDGUX=REAL(NDGUXG,JPRB)
  DO JROF = KSTART, KPROF
    ZGMDTX (JROF)=0.5_JPRB*PGM(JROF)*RTDT/EDELX
    ZGMDTY (JROF)=0.5_JPRB*PGM(JROF)*RTDT/EDELY
    ZINEZV(JROF)=MAX(0.0_JPRB,SIGN(1.0_JPRB,(PINDX(JROF)-ZDLUN)*&
     & (ZDLUX-PINDX(JROF))))*&
     & MAX(0.0_JPRB,SIGN(1.0_JPRB,(PINDY(JROF)-ZDGUN)*(ZDGUX-PINDY(JROF))))  
  ENDDO
! * Retrieve the origin point coordinates from LAPINEA
!   for "2 Omega vectorial a k" recalculation.
  ZLON(KSTART:KPROF,:)=PSINLA(KSTART:KPROF,:)
  ZLAT(KSTART:KPROF,:)=PCOPHI(KSTART:KPROF,:)
ENDIF

IF (LVERCOR) THEN
! * [vertical weight]_l =
!   {[delta B]_l (rs**2/a**2)_l} / {sum_k=1_to_k=L [delta B]_k (rs**2/a**2)_k}
  ZVWEI(KSTART:KPROF,1:NFLEVG)=PB2VCVWEI(KSTART:KPROF,1:NFLEVG)
ELSE
! * [vertical weight]_l = [delta B]_l
  DO JLEV=1,NFLEVG
    ZVWEI(KSTART:KPROF,JLEV)=VDELB(JLEV)
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!*       2.    INTERPOLATIONS AT THE ORIGIN POINT AND UPDATE EQNS RHS
!              ------------------------------------------------------

!        2.1   INTERPOLATIONS.

! * Variable "DEF" used in the SLHD scheme, and computation of ZOSC:

IF (LLSLHD) THEN
  CALL LARCINB_DEF( &
   ! --- INPUT ---------------------------------------------------------
   & KASLB1,KPROMA,KSTART,KPROF,NFLEVG,KFLDN,KFLDX,&
   & KL0,RTDT,PDLO,PDLAT,PDVER,POUT,PB1_DEF0,PB2_DEF0,&
   ! --- OUTPUT --------------------------------------------------------
   & ZOSC,&
   ! --- INPUT-TEST ----------------------------------------------------
   & 'LARCINB_DEF')  
ENDIF

! * Layer quantities:

CALL LAINOR(CDCONF,&
 & KASLB1,KPROMA,KPROMVC,&
 & KSTART,KPROF,NFLEVG,KFLDN,KFLDX,&
 & IHVIO,LFINDVSEP,LLADJO,&
 & LVERCOR,LADVFW,&
 & NVLAG,NWLAG,NTLAG,NSVDLAG,NSPDLAG,&
 & LRPLANE,LNHDYN,&
 & LQMW,LQMHW,LQMT,LQMHT,LQMP,LQMHP,&
 & LQMVD,LQMHVD,LQMPD,LQMHPD,&
 & LDSLPHY,LL2TLFFO,&
 & PURL9,PVRL9,&
 & PUL9,PVL9,PUL0,PVL0,PTL9,PTL0,&
 & PGFLL9,PGFLSPL9,PCL9,PX9,&
 & PVWVL9,PVWVL0,PSVDAUXL9,PSPDL9,PSPDL0,PYL9,&
 !-------- PC_NOTR arrays (jv, 03/2002) ---
 & PCUL9  , PCVL9  ,PCTL9,&
 & PCSPDL9, PCVWVL9,PCSPL9,&
 !-----------------------------------------
 & PVCRSSAL9,&
 & PULP9,PVLP9,PTLP9,PGFLLP9,&
 & NSTTYP,ZDSTRET,RC2M1,RC2P1,RPI,ZDEPI,&
 & RLOCEN,RMUCEN,&
 & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PCOSCO,PSINCO,PSINLA,PCOPHI,&
 & KL0,KLH0,PDLO,&
 & PDLAT,PCLA,KLEV,PDVER,PVINTW,PVINTWS,PVDERW,PHVW,&
 & PDBBCL9,PDPHIL9,PGWSL9,&
 & ZOSC,&
 & KVSEPC,KVSEPL,&
 & ZLON,ZLAT,&
 & PQX,PQY,&
 & ZDP9,ZU9,ZV9,ZT9,&
 & ZGFL9,ZC9,ZVWV9,ZSVDAUX9,ZSPD9,ZY9,&
 !-------- PC_NOTR arrays (jv, 03/2002) ---
 & ZCU9  , ZCV9  ,ZCT9,&
 & ZCSPD9, ZCVWV9,ZCSP9,&
 !-----------------------------------------
 & ZVCRSSA9,&
 & ZUZ9,ZVZ9,&
 & ZUP9,ZVP9,PTP9,PGFLP9,&
 & ZDBBC9,ZDPHI9,ZGWS9,&
 & 'LAINOR')  

! * Interlayer quantities:
IF (LNHDYN.AND.LGWADV) THEN
  CALL LAINORH( &
   ! --- INPUT --------------------------------------------------------------
   & KASLB1,KPROMA,KSTART,KPROF,NFLEVG,KFLDN,KFLDX,&
   & NSVDLAG,LQMVD,LQMHVD,&
   & PVWVL9,PVWVL0,&
   & KL0H,PDLOH,PDLATH,PCLAH,PDVERH,PVINTWH,&
   ! --- OUTPUT -------------------------------------------------------------
   & ZVWV9,&
   ! --- INPUT-TEST ---------------------------------------------------------
   & 'LAINORH')  
ENDIF

!*       2.2   ADD QUANTITIES INTERPOLATED AT THE ORIGIN POINT
!              TO ARRAYS P(X)T1 FOR CONTINUITY EQUATION.

!        2.2.1 ADD INTERPOLATED TERMS.

IF (NVLAG == 2) THEN
  IF(LVERTFE) THEN
    CALL ABOR1(' LVERTFE=.T. NOT COMPATIBLE WITH NVLAG == 2')
  ENDIF

  DO JLEV=1,NFLEVG
    PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)+ZVWEI(KSTART:KPROF,JLEV)* &
     & (ZDP9(KSTART:KPROF,JLEV)+ZC9(KSTART:KPROF,JLEV))  
  ENDDO

ELSEIF (NVLAG == 3.OR.NVLAG == 4) THEN

  IF(LVERTFE) THEN
!   * valid only for lvercor=.F.!!!
    DO JLEV=1,NFLEVG
      ZSPT1(KSTART:KPROF,JLEV)=VDELB(JLEV)*VRDETAH(JLEV)&
       & *(ZDP9(KSTART:KPROF,JLEV)+ZC9(KSTART:KPROF,JLEV))  
    ENDDO
    CALL VERINT(KPROMA,KSTART,KPROF,NFLEVG,ZSPT1,ZSPTO,0)
    PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)+ZSPTO(KSTART:KPROF,NFLEVG+1)
  ELSE
    DO JLEV=1,NFLEVG
      PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)+ZVWEI(KSTART:KPROF,JLEV)*&
       & (ZDP9(KSTART:KPROF,JLEV)+ZC9(KSTART:KPROF,JLEV))  
    ENDDO
  ENDIF
ENDIF

!        2.2.2 COMPUTE "rs/a" AT t+dt.

IF (LLNEED_RS1) THEN
! * compute "prehyds"(t+dt):
  DO JROF=KSTART,KPROF
    ZPREHYD1H(JROF,NFLEVG)=EXP(PSPT1(JROF))
  ENDDO
! * compute "prehyd"(t+dt) on interlayers:
  CALL GPPREH(KPROMVC,KSTART,KPROF,NFLEVG,VAH,VBH,ZPREHYD1H)
! * compute "prehyd"(t+dt) on layers:
  CALL GPXYB(KPROMVC,KSTART,KPROF,NFLEVG,VDELB,VC,&
   & ZPREHYD1H,ZDELP1(1,1),ZRDELP1,ZLNPR1,ZALPH1,ZRTGR1,ZRPRE1,ZRPP1)  
  CALL GPPREF(KPROMVC,KSTART,KPROF,NFLEVG,VAH,VBH,ZALPH1,ZPREHYD1H,ZPREHYD1F)
! * compute "rs/a"(t+dt) on layers:
!   (actually only 'ZVCRSSA1F' and 'ZVCASRS1F' are useful).
  CALL GPVCRS(KPROMVC,KSTART,KPROF,NFLEVG,&
   & ZPREHYD1F,ZPREHYD1H,ZVCRSSA1F,ZVCRSSA1H,ZVCASRS1F,ZVCASRS1H,&
   & 'GPVCRS')  
ENDIF

!*       2.3   ADD QUANTITIES INTERPOLATED AT THE ORIGIN
!              POINTS TO ARRAYS P(X)T1 FOR EQUATIONS OTHER THAN
!              CONTINUITY EQUATION.

!        2.3.1a ADD GENERAL CONTRIBUTIONS IN P[X]T1.

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF
    ZPP=PQX(JROF,JLEV)*PGNORDM(JROF)-PQY(JROF,JLEV)*PGNORDL(JROF)
    ZQQ=PQY(JROF,JLEV)*PGNORDM(JROF)+PQX(JROF,JLEV)*PGNORDL(JROF)
    PUT1(JROF,JLEV)=PUT1(JROF,JLEV)+ZPP*ZU9(JROF,JLEV)+ZQQ*ZV9(JROF,JLEV)
    PVT1(JROF,JLEV)=PVT1(JROF,JLEV)-ZQQ*ZU9(JROF,JLEV)+ZPP*ZV9(JROF,JLEV)
    IF( LDSLPHY ) THEN
      PUP9(JROF,JLEV)=ZPP*ZUP9(JROF,JLEV)+ZQQ*ZVP9(JROF,JLEV)
      PVP9(JROF,JLEV)=-ZQQ*ZUP9(JROF,JLEV)+ZPP*ZVP9(JROF,JLEV)
    ENDIF
  ENDDO
ENDDO

PTT1(KSTART:KPROF,1:NFLEVG)=PTT1(KSTART:KPROF,1:NFLEVG) &
 & +ZT9(KSTART:KPROF,1:NFLEVG)  
DO JGFL=1,YGFL%NUMFLDS
  IF(YGFLC(JGFL)%LADV) THEN
    PGFLT1(KSTART:KPROF,1:NFLEVG,YGFLC(JGFL)%MP1)=&
     & PGFLT1(KSTART:KPROF,1:NFLEVG,YGFLC(JGFL)%MP1)+&
     & ZGFL9(KSTART:KPROF,1:NFLEVG,JGFL)  
  ENDIF
ENDDO

IF(LNHDYN) THEN
  PVWVT1(KSTART:KPROF,1:NFLEVG)=PVWVT1(KSTART:KPROF,1:NFLEVG) &
   & +ZVWV9(KSTART:KPROF,1:NFLEVG)  
  IF (LGWADV) THEN
    PVWVTOPT1(KSTART:KPROF)=PVWVTOPT1(KSTART:KPROF) &
     & +ZVWV9(KSTART:KPROF,0)  
  ENDIF
  IF (NVDVAR == 4) THEN
    PSVDAUXT1(KSTART:KPROF,1:NFLEVG)=PSVDAUXT1(KSTART:KPROF,1:NFLEVG) &
     & +ZSVDAUX9(KSTART:KPROF,1:NFLEVG)  
  ENDIF
  PSPDT1(KSTART:KPROF,1:NFLEVG)=PSPDT1(KSTART:KPROF,1:NFLEVG) &
   & +ZSPD9(KSTART:KPROF,1:NFLEVG)  
ENDIF

!        2.3.1b ADD GENERAL CONTRIBUTIONS IN PC[X]T1 or PYT1.

IF(LNHDYN.AND.LPC_OLD)THEN
  PYT1(KSTART:KPROF,1:NFLEVG)=&
   & PYT1(KSTART:KPROF,1:NFLEVG)+ZY9(KSTART:KPROF,1:NFLEVG)  
ELSEIF( LPC_NOTR )THEN

  PCUT1(KSTART:KPROF,1:NFLEVG)=&
   & PCUT1(KSTART:KPROF,1:NFLEVG)+ZCU9(KSTART:KPROF,1:NFLEVG)  

  PCVT1(KSTART:KPROF,1:NFLEVG)=&
   & PCVT1(KSTART:KPROF,1:NFLEVG)+ZCV9(KSTART:KPROF,1:NFLEVG)  

  PCTT1(KSTART:KPROF,1:NFLEVG)=&
   & PCTT1(KSTART:KPROF,1:NFLEVG)+ZCT9(KSTART:KPROF,1:NFLEVG)  

  IF( LNHDYN )THEN
    PCSPDT1(KSTART:KPROF,1:NFLEVG)=&
     & PCSPDT1(KSTART:KPROF,1:NFLEVG)+ZCSPD9(KSTART:KPROF,1:NFLEVG)  
    PCVWVT1(KSTART:KPROF,1:NFLEVG)=&
     & PCVWVT1(KSTART:KPROF,1:NFLEVG)+ZCVWV9(KSTART:KPROF,1:NFLEVG)  
    IF (LGWADV) THEN
      PCVWVTOPT1(KSTART:KPROF)=&
       & PCVWVTOPT1(KSTART:KPROF)+ZCVWV9(KSTART:KPROF,0)  
    ENDIF
  ENDIF

  DO JLEV=1,NFLEVG
    PCSPT1(KSTART:KPROF)=&
     & PCSPT1(KSTART:KPROF)+ZVWEI(KSTART:KPROF,JLEV)*ZCSP9(KSTART:KPROF,JLEV)  
  ENDDO

ENDIF

!        2.3.2 SPECIAL TREATMENT OF CORIOLIS TERM:

LLCOMPUTE_OMVAK_O= &
 & (((.NOT.LVERCOR).AND.LADVF).OR.(LVERCOR.AND.(LADVF.OR.LADVFW)))  

IF (LLCOMPUTE_OMVAK_O) THEN
! * Analytical computation of "2 Omega wedge a k" at "O":
  IF (LRPLANE) THEN
!   * calculation of LACONE done already in ELARCHE -> results are in
!     zlon, zlat tables.
    ZU9(KSTART:KPROF,1:NFLEVG)=ZLON(KSTART:KPROF,1:NFLEVG)
    ZV9(KSTART:KPROF,1:NFLEVG)=ZLAT(KSTART:KPROF,1:NFLEVG)
  ELSE
    CALL LACONE(KPROMA,KSTART,KPROF,NFLEVG,NSTTYP,&
     & ROMEGA,ZDSTRET,RC2M1,RC2P1,RMUCEN,RA,RPI,&
     & ZLON,ZLAT,ZU9,ZV9)  
  ENDIF
ENDIF

IF (LVERCOR.AND.LADVFW) THEN
  IF (LADVF) THEN
!   * Replace "2 Omega wedge a k" by "2 Omega wedge rs k".
    ZU9(KSTART:KPROF,1:NFLEVG)= &
     & ZU9(KSTART:KPROF,1:NFLEVG)*ZVCRSSA9(KSTART:KPROF,1:NFLEVG)  
    ZV9(KSTART:KPROF,1:NFLEVG)= &
     & ZV9(KSTART:KPROF,1:NFLEVG)*ZVCRSSA9(KSTART:KPROF,1:NFLEVG)  
  ELSE
!   * Replace "2 Omega wedge a k" by "2 Omega wedge (rs-a) k".
    ZU9(KSTART:KPROF,1:NFLEVG)= &
     & ZU9(KSTART:KPROF,1:NFLEVG)*(ZVCRSSA9(KSTART:KPROF,1:NFLEVG)-1.0_JPRB)  
    ZV9(KSTART:KPROF,1:NFLEVG)= &
     & ZV9(KSTART:KPROF,1:NFLEVG)*(ZVCRSSA9(KSTART:KPROF,1:NFLEVG)-1.0_JPRB)  
  ENDIF
ENDIF

IF (LLCOMPUTE_OMVAK_O) THEN
! * Add the content of "pu9,pv9" to "put1,pvt1":
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      ZPP=PQX(JROF,JLEV)*PGNORDM(JROF)-PQY(JROF,JLEV)*PGNORDL(JROF)
      ZQQ=PQY(JROF,JLEV)*PGNORDM(JROF)+PQX(JROF,JLEV)*PGNORDL(JROF)
      PUT1(JROF,JLEV)=PUT1(JROF,JLEV)+ZPP*ZU9(JROF,JLEV)+ZQQ*ZV9(JROF,JLEV)
      PVT1(JROF,JLEV)=PVT1(JROF,JLEV)-ZQQ*ZU9(JROF,JLEV)+ZPP*ZV9(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

!        2.3.3 ADD CORIOLIS TERM AT "F" WHEN NOT DONE IN ROUTINE "LATTEX"

! * Involves the cases of lvercor=.true. when "rs/a" is needed at t+dt.
!   In this case work cannot be done in routine "LATTEX" because
!   at this stage of calculations "rs/a"(t+dt) is not yet available.

IF (LVERCOR.AND.LADVFW) THEN
  IF (LADVF) THEN
!   * Substract "2 Omega wedge rs k" at F and t+dt to (put1,pvt1)
!     to obtain (U,V)(t+dt) from ((U,V)+2 Omega wedge rs k)(t+dt):
    DO JLEV=1,NFLEVG
      PUT1(KSTART:KPROF,JLEV)=PUT1(KSTART:KPROF,JLEV) &
       & -POMVRL(KSTART:KPROF)*ZVCRSSA1F(KSTART:KPROF,JLEV)  
      PVT1(KSTART:KPROF,JLEV)=PVT1(KSTART:KPROF,JLEV) &
       & -POMVRM(KSTART:KPROF)*ZVCRSSA1F(KSTART:KPROF,JLEV)  
    ENDDO
  ELSE
!   * Substract "2 Omega wedge (rs-a) k" at F and t+dt to (put1,pvt1)
!     to obtain (U,V)(t+dt) from ((U,V)+2 Omega wedge (rs-a) k)(t+dt):
    DO JLEV=1,NFLEVG
      PUT1(KSTART:KPROF,JLEV)=PUT1(KSTART:KPROF,JLEV) &
       & -POMVRL(KSTART:KPROF)*(ZVCRSSA1F(KSTART:KPROF,JLEV)-1.0_JPRB)  
      PVT1(KSTART:KPROF,JLEV)=PVT1(KSTART:KPROF,JLEV) &
       & -POMVRM(KSTART:KPROF)*(ZVCRSSA1F(KSTART:KPROF,JLEV)-1.0_JPRB)  
    ENDDO
  ENDIF
ENDIF

!        2.3.4 SPECIAL TREATMENT OF CORIOLIS TERM:
!              CASE "L2TLFF=T".

! * Refined calculation of the origin point.
!   Refined treatment of Coriolis term in 2TL scheme (or in 3TL SLI scheme).
!   Works for the following configurations:
!    - LVERCOR=.F.: 3TL SLI scheme, LADVF=.T. or 2TL SL scheme, LADVF=.T.
!    - LVERCOR=.T.: 3TL SLI scheme, (LADVF=.T. or LADVFW=.T.) or
!                   2TL SL scheme, (LADVF=.T. or LADVFW=.T.)
!    - NWLAG=3.

IF (L2TLFF) THEN

  IF (LRPLANE) THEN

!   * compute new origin point:
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
!       * old rotation and vector deplacement:
        ZPP=PQX(JROF,JLEV)*PGNORDM(JROF)-PQY(JROF,JLEV)*PGNORDL(JROF)
        ZQQ=PQY(JROF,JLEV)*PGNORDM(JROF)+PQX(JROF,JLEV)*PGNORDL(JROF)
!       * new estimate of trajectory (a/rs)*wind:
!         at this stage (put1,pvt1) contains wind;
!         (puf,pvf) and (zuz9,zvz9) contain (a/rs)*wind.
        IF (LVERCOR) THEN
          ZUT1(JROF,JLEV)=RW2TLFF*0.5_JPRB*&
           & (ZVCASRS1F(JROF,JLEV)*PUT1(JROF,JLEV) + ZUZ9(JROF,JLEV))&
           & +(1.0_JPRB-RW2TLFF)*PUF(JROF,JLEV)  
          ZVT1(JROF,JLEV)=RW2TLFF*0.5_JPRB*&
           & (ZVCASRS1F(JROF,JLEV)*PVT1(JROF,JLEV) + ZVZ9(JROF,JLEV))&
           & +(1.0_JPRB-RW2TLFF)*PVF(JROF,JLEV)  
        ELSE
          ZUT1(JROF,JLEV)=RW2TLFF*0.5_JPRB*(PUT1(JROF,JLEV) + ZUZ9(JROF,JLEV))&
           & +(1.0_JPRB-RW2TLFF)*PUF(JROF,JLEV)  
          ZVT1(JROF,JLEV)=RW2TLFF*0.5_JPRB*(PVT1(JROF,JLEV) + ZVZ9(JROF,JLEV))&
           & +(1.0_JPRB-RW2TLFF)*PVF(JROF,JLEV)  
        ENDIF
!       * subtract old estimate of advected Coriolis term:
!         ("2 Omega wedge a k", "2 Omega wedge (rs-a) k"
!         or "2 Omega wedge rs k" evaluated at O
!         according to the value of (LVERCOR,LADVF,LADVFW)). 
        PUT1(JROF,JLEV)=PUT1(JROF,JLEV)&
         & -ZPP*ZU9(JROF,JLEV)-ZQQ*ZV9(JROF,JLEV)  
        PVT1(JROF,JLEV)=PVT1(JROF,JLEV)&
         & +ZQQ*ZU9(JROF,JLEV)-ZPP*ZV9(JROF,JLEV)  
!       * compute the new origin point ON:
        ZTXO=PINDX(JROF)-2.0_JPRB*ZUT1(JROF,JLEV)*ZGMDTX(JROF)
        ZTYO=PINDY(JROF)-2.0_JPRB*ZVT1(JROF,JLEV)*ZGMDTY(JROF)
        ZLON(JROF,JLEV)=ZTXO*ZINEZV(JROF)+PINDX(JROF)*(1.0_JPRB-ZINEZV(JROF))
        ZLAT(JROF,JLEV)=ZTYO*ZINEZV(JROF)+PINDY(JROF)*(1.0_JPRB-ZINEZV(JROF))
        ZTXO=MIN(MAX(ZTXO,ZDLUN),ZDLUX)
        ZTYO=MIN(MAX(ZTYO,ZDGUN),ZDGUX)
        PCOSCO(JROF,JLEV)=ZTXO*ZINEZV(JROF)+PINDX(JROF)*(1.0_JPRB-ZINEZV(JROF))
        PSINCO(JROF,JLEV)=ZTYO*ZINEZV(JROF)+PINDY(JROF)*(1.0_JPRB-ZINEZV(JROF))
      ENDDO
    ENDDO
!   * compute rotation matrix and Coriolis term "2 Omega wedge a k"
!     at the new origin point ON.
    CALL ELARCHE(KPROMA,KSTART,KPROF,NFLEVG,&
     & PGEMU,PGSQM2,PGECLO,PGESLO,&
     & PCOSCO,PSINCO,PQX,PQY,ZLON,ZLAT)  
    ZU9(KSTART:KPROF,1:NFLEVG)=ZLON(KSTART:KPROF,1:NFLEVG)
    ZV9(KSTART:KPROF,1:NFLEVG)=ZLAT(KSTART:KPROF,1:NFLEVG)
    IF (LVERCOR.AND.LADVFW) THEN
      IF (LADVF) THEN
!       * multiply by (rs/a) at O to obtain "(rs/a)_O (2 Omega wedge a k)_ON".
        ZU9(KSTART:KPROF,1:NFLEVG)=&
         & ZU9(KSTART:KPROF,1:NFLEVG)*ZVCRSSA9(KSTART:KPROF,1:NFLEVG)  
        ZV9(KSTART:KPROF,1:NFLEVG)=&
         & ZV9(KSTART:KPROF,1:NFLEVG)*ZVCRSSA9(KSTART:KPROF,1:NFLEVG)  
      ELSE
!       * multiply by (rs/a - 1) at O
!         to obtain "(rs/a - 1)_O (2 Omega wedge a k)_ON".
        ZU9(KSTART:KPROF,1:NFLEVG)=&
         & ZU9(KSTART:KPROF,1:NFLEVG)*(ZVCRSSA9(KSTART:KPROF,1:NFLEVG)-1.0_JPRB)  
        ZV9(KSTART:KPROF,1:NFLEVG)=&
         & ZV9(KSTART:KPROF,1:NFLEVG)*(ZVCRSSA9(KSTART:KPROF,1:NFLEVG)-1.0_JPRB)  
      ENDIF
    ENDIF
!   * add new estimate of advected Coriolis term:
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        ZPP=PQX(JROF,JLEV)*PGNORDM(JROF)-PQY(JROF,JLEV)*PGNORDL(JROF)
        ZQQ=PQY(JROF,JLEV)*PGNORDM(JROF)+PQX(JROF,JLEV)*PGNORDL(JROF)
        PUT1(JROF,JLEV)=PUT1(JROF,JLEV)&
         & +ZPP*ZU9(JROF,JLEV)+ZQQ*ZV9(JROF,JLEV)  
        PVT1(JROF,JLEV)=PVT1(JROF,JLEV)&
         & -ZQQ*ZU9(JROF,JLEV)+ZPP*ZV9(JROF,JLEV)  
      ENDDO
    ENDDO

  ELSE

!   * compute new origin point:
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
!       * old rotation and vector deplacement:
        ZPP=PQX(JROF,JLEV)*PGNORDM(JROF)-PQY(JROF,JLEV)*PGNORDL(JROF)
        ZQQ=PQY(JROF,JLEV)*PGNORDM(JROF)+PQX(JROF,JLEV)*PGNORDL(JROF)
        ZPP9=PQX(JROF,JLEV)
        ZQQ9=PQY(JROF,JLEV)
        ZPP1=PGNORDM(JROF)
        ZQQ1=-PGNORDL(JROF)
!       * new estimate of trajectory (a/rs)*wind:
!         at this stage (put1,pvt1) contains wind;
!         (puf,pvf) and (zuz9,zvz9) contain (a/rs)*wind.
        IF (LVERCOR) THEN
          ZUT1(JROF,JLEV)=RW2TLFF*0.5_JPRB*(&
           & ZPP1*ZVCASRS1F(JROF,JLEV)*PUT1(JROF,JLEV)&
           & +ZQQ1*ZVCASRS1F(JROF,JLEV)*PVT1(JROF,JLEV)&
           & +ZPP9*ZUZ9(JROF,JLEV)+ZQQ9*ZVZ9(JROF,JLEV))&
           & +(1.0_JPRB-RW2TLFF)*(ZPP1*PUF(JROF,JLEV)+ZQQ1*PVF(JROF,JLEV))  
          ZVT1(JROF,JLEV)=RW2TLFF*0.5_JPRB*(&
           & -ZQQ1*ZVCASRS1F(JROF,JLEV)*PUT1(JROF,JLEV)&
           & +ZPP1*ZVCASRS1F(JROF,JLEV)*PVT1(JROF,JLEV)&
           & -ZQQ9*ZUZ9(JROF,JLEV)+ZPP9*ZVZ9(JROF,JLEV))&
           & +(1.0_JPRB-RW2TLFF)*(-ZQQ1*PUF(JROF,JLEV)+ZPP1*PVF(JROF,JLEV))  
        ELSE
          ZUT1(JROF,JLEV)=RW2TLFF*0.5_JPRB*(&
           & ZPP1*PUT1(JROF,JLEV)+ZQQ1*PVT1(JROF,JLEV)&
           & +ZPP9*ZUZ9(JROF,JLEV)+ZQQ9*ZVZ9(JROF,JLEV))&
           & +(1.0_JPRB-RW2TLFF)*(ZPP1*PUF(JROF,JLEV)+ZQQ1*PVF(JROF,JLEV))  
          ZVT1(JROF,JLEV)=RW2TLFF*0.5_JPRB*(&
           & -ZQQ1*PUT1(JROF,JLEV)+ZPP1*PVT1(JROF,JLEV)&
           & -ZQQ9*ZUZ9(JROF,JLEV)+ZPP9*ZVZ9(JROF,JLEV))&
           & +(1.0_JPRB-RW2TLFF)*(-ZQQ1*PUF(JROF,JLEV)+ZPP1*PVF(JROF,JLEV))  
        ENDIF
!       * subtract old estimate of advected Coriolis term:
!         ("2 Omega wedge a k", "2 Omega wedge (rs-a) k"
!         or "2 Omega wedge rs k" evaluated at O
!         according to the value of (LVERCOR,LADVF,LADVFW)). 
        PUT1(JROF,JLEV)=PUT1(JROF,JLEV)&
         & -ZPP*ZU9(JROF,JLEV)-ZQQ*ZV9(JROF,JLEV)  
        PVT1(JROF,JLEV)=PVT1(JROF,JLEV)&
         & +ZQQ*ZU9(JROF,JLEV)-ZPP*ZV9(JROF,JLEV)  
!       * compute the new origin point ON:
        ZPHI=0.5_JPRB*RTDT*SQRT(ZUT1(JROF,JLEV)*ZUT1(JROF,JLEV)&
         & +ZVT1(JROF,JLEV)*ZVT1(JROF,JLEV))/RA  
        ZCOPHI=1.0_JPRB-0.5_JPRB*ZPHI*ZPHI
        ZSINX=ZCOPHI*RTDT*(1.0_JPRB-ZPHI*ZPHI/6.0_JPRB)/RA
        PSINLA(JROF,JLEV)=PGEMU(JROF)*(2.0_JPRB*ZCOPHI*ZCOPHI-1.0_JPRB)&
         & -ZVT1(JROF,JLEV)*PGSQM2(JROF)*ZSINX  
        PCOSCO(JROF,JLEV)=PGSQM2(JROF)*(2.0_JPRB*ZCOPHI*ZCOPHI-1.0_JPRB)&
         & +ZVT1(JROF,JLEV)*PGEMU(JROF)*ZSINX  
        PSINCO(JROF,JLEV)=-ZUT1(JROF,JLEV)*ZSINX
        PCOPHI(JROF,JLEV)=2.0_JPRB*ZCOPHI*ZCOPHI-1.0_JPRB
      ENDDO
    ENDDO
!   * compute rotation matrix and Coriolis term "2 Omega wedge a k"
!      at the new origin point ON.
    CALL LARCHE(KPROMA,KSTART,KPROF,NFLEVG,NSTTYP,ZDSTRET,&
     & RC2M1,RC2P1,RPI,ZDEPI,RLOCEN,RMUCEN,&
     & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
     & PCOSCO,PSINCO,PSINLA,PCOPHI,1,ZLON,ZLAT,PQX,PQY)  
    CALL LACONE(KPROMA,KSTART,KPROF,NFLEVG,NSTTYP,&
     & ROMEGA,ZDSTRET,RC2M1,RC2P1,RMUCEN,RA,RPI,&
     & ZLON,ZLAT,ZU9,ZV9)  
    IF (LVERCOR.AND.LADVFW) THEN
      IF (LADVF) THEN
!       * multiply by (rs/a) at O to obtain "(rs/a)_O (2 Omega wedge a k)_ON".
        ZU9(KSTART:KPROF,1:NFLEVG)=&
         & ZU9(KSTART:KPROF,1:NFLEVG)*ZVCRSSA9(KSTART:KPROF,1:NFLEVG)  
        ZV9(KSTART:KPROF,1:NFLEVG)=&
         & ZV9(KSTART:KPROF,1:NFLEVG)*ZVCRSSA9(KSTART:KPROF,1:NFLEVG)  
      ELSE
!       * multiply by (rs/a - 1) at O
!         to obtain "(rs/a - 1)_O (2 Omega wedge a k)_ON".
        ZU9(KSTART:KPROF,1:NFLEVG)=&
         & ZU9(KSTART:KPROF,1:NFLEVG)*(ZVCRSSA9(KSTART:KPROF,1:NFLEVG)-1.0_JPRB)  
        ZV9(KSTART:KPROF,1:NFLEVG)=&
         & ZV9(KSTART:KPROF,1:NFLEVG)*(ZVCRSSA9(KSTART:KPROF,1:NFLEVG)-1.0_JPRB)  
      ENDIF
    ENDIF
!   * add new estimate of advected Coriolis term:
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        ZPP=PQX(JROF,JLEV)*PGNORDM(JROF)-PQY(JROF,JLEV)*PGNORDL(JROF)
        ZQQ=PQY(JROF,JLEV)*PGNORDM(JROF)+PQX(JROF,JLEV)*PGNORDL(JROF)
        PUT1(JROF,JLEV)=PUT1(JROF,JLEV)&
         & +ZPP*ZU9(JROF,JLEV)+ZQQ*ZV9(JROF,JLEV)  
        PVT1(JROF,JLEV)=PVT1(JROF,JLEV)&
         & -ZQQ*ZU9(JROF,JLEV)+ZPP*ZV9(JROF,JLEV)  
      ENDDO
    ENDDO

  ENDIF

ENDIF

!        2.3.5 CONVERT "gw" TOWARDS "d-hat"
!              and the corresponding SI term WHEN REQUIRED 
!              + diagnostic BBC in NH

IF(LGWADV.OR.LRDBBC) THEN
  ! * allocate arrays for storing rssavnabla(orog)=M*vnabla'(orog).
  ALLOCATE(ZOROGL_SR(KPROMA)) 
  ALLOCATE(ZOROGM_SR(KPROMA)) 
  ZOROGL_SR(KSTART:KPROF)=PGM(KSTART:KPROF)*POROGL_RE(KSTART:KPROF)
  ZOROGM_SR(KSTART:KPROF)=PGM(KSTART:KPROF)*POROGM_RE(KSTART:KPROF)
ENDIF

IF(LGWADV) THEN

  ! * allocate ZVWVT1, ZSVDT1 and ZD3Y1.
  ALLOCATE (ZVWVT1(KPROMA,0:NFLEVG))
  ALLOCATE (ZSVDT1(KPROMA,NFLEVG))
  IF (NVDVAR == 4) ALLOCATE (ZD3Y1(KPROMA,NFLEVG))

  ! * "gw(surf) is assumed to be equal to vecV(l=L)*gradorog
  !   (case LVSLWBC=F). Case LVSLWBC=T is not yet coded.
  PVWVT1(KSTART:KPROF,NFLEVG)=&
   & PUT1(KSTART:KPROF,NFLEVG)*ZOROGL_SR(KSTART:KPROF)&
   & +PVT1(KSTART:KPROF,NFLEVG)*ZOROGM_SR(KSTART:KPROF)  

  ! * Copy PVWVT1 and PVWVTOPT1 in ZVWVT1:
  ZVWVT1(KSTART:KPROF,1:NFLEVG)=PVWVT1(KSTART:KPROF,1:NFLEVG)
  ZVWVT1(KSTART:KPROF,0)=PVWVTOPT1(KSTART:KPROF)

  ! * here, futur call to GNHY to compute term "Y" at t+dt;
  !   only for case nvdvar == 4;
  !   result stored in array ZD3Y1.

  ! * "gw" -> "d".
  !   Not yet coded for NVDVAR==4 (this case requires the
  !   computation of term "Y" at "t+dt" stored in ZD3Y1).
  CALL GNHGW2SVD( &
   ! --- INPUT ------------------------------------
   & KSTART,KPROF,&
   & PSPT1,PTT1,PSPDT1,ZD3Y1,ZVWVT1,&
   ! --- OUTPUT -----------------------------------
   & ZSVDT1)  

  ! * Transfer ZSVDT1 into PVWVT1.
  PVWVT1(KSTART:KPROF,1:NFLEVG)=ZSVDT1(KSTART:KPROF,1:NFLEVG)

  ! * Convert the SI term:
  !   Currently coded for NVDVAR=0 only.
  !   Has to be moved in a new routine GNH_GWSI_2_SVDSI
  !    when coding the other cases.
  DO JLEV=NFLEVG,2,-1
    PVWVSI(KSTART:KPROF,JLEV)=&
     & (PVWVSI(KSTART:KPROF,JLEV-1)-PVWVSI(KSTART:KPROF,JLEV))/SIDPHI(JLEV)  
  ENDDO
  PVWVSI(KSTART:KPROF,1)=&
   & (PVWVTOPSI(KSTART:KPROF)-PVWVSI(KSTART:KPROF,1))/SIDPHI(1)  

  ! * from now on PVWVTOPSI and PVWVTOPT1 are not used any longer.

  ! * deallocate arrays (zvwvt1,zsvdt1,zd3y1).
  IF (ALLOCATED (ZVWVT1)) DEALLOCATE(ZVWVT1)
  IF (ALLOCATED (ZSVDT1)) DEALLOCATE(ZSVDT1)
  IF (ALLOCATED (ZD3Y1)) DEALLOCATE(ZD3Y1)

ENDIF

IF (LRDBBC) THEN
  ! * Diagnostic BBC in NH:
  PVWVT1(KSTART:KPROF,NFLEVG) = PVWVT1(KSTART:KPROF,NFLEVG) &
   & - 0.5_JPRB*(ZDPHI9(KSTART:KPROF)+PDPHIT1(KSTART:KPROF)) &
   & * (PUT1(KSTART:KPROF,NFLEVG)*ZOROGL_SR(KSTART:KPROF) &
   & + PVT1(KSTART:KPROF,NFLEVG)*ZOROGM_SR(KSTART:KPROF) &
   & - ZGWS9(KSTART:KPROF))-(ZDBBC9(KSTART:KPROF)+PDBBCT1(KSTART:KPROF))  
ENDIF

IF(LGWADV.OR.LRDBBC) THEN
  ! * deallocate arrays (zorogl_sr,zorogm_sr).
  IF (ALLOCATED(ZOROGL_SR)) DEALLOCATE(ZOROGL_SR)
  IF (ALLOCATED(ZOROGM_SR)) DEALLOCATE(ZOROGM_SR)
ENDIF

!     ------------------------------------------------------------------

!*       4.    DEALLOCATIONS
!              -------------

IF(LLSLHD) THEN
  IF(ALLOCATED(ZOSC)) DEALLOCATE(ZOSC)
ENDIF

IF( LDSLPHY ) THEN
  IF( ALLOCATED(ZUP9) ) DEALLOCATE(ZUP9)
  IF( ALLOCATED(ZVP9) ) DEALLOCATE(ZVP9)
ENDIF

IF(LNHDYN) THEN
  IF (ALLOCATED (ZVWV9)) DEALLOCATE (ZVWV9)
  IF (ALLOCATED (ZSVDAUX9)) DEALLOCATE (ZSVDAUX9)
  IF (ALLOCATED (ZSPD9)) DEALLOCATE (ZSPD9)
  IF (LRDBBC) THEN
    IF (ALLOCATED (ZDBBC9)) DEALLOCATE (ZDBBC9)
    IF (ALLOCATED (ZDPHI9)) DEALLOCATE (ZDPHI9)
    IF (ALLOCATED (ZGWS9))  DEALLOCATE (ZGWS9)
  ENDIF
ENDIF
IF(LNHDYN.AND.LPC_OLD)THEN
  IF (ALLOCATED (ZY9)) DEALLOCATE (ZY9)
ELSEIF( LPC_NOTR )THEN
  IF (ALLOCATED (ZCU9))   DEALLOCATE (ZCU9)
  IF (ALLOCATED (ZCV9))   DEALLOCATE (ZCV9)
  IF (ALLOCATED (ZCT9))   DEALLOCATE (ZCT9)
  IF (ALLOCATED (ZCSP9))  DEALLOCATE (ZCSP9)
  IF( LNHDYN )THEN
    IF (ALLOCATED (ZCSPD9)) DEALLOCATE (ZCSPD9)
    IF (ALLOCATED (ZCVWV9)) DEALLOCATE (ZCVWV9)
  ENDIF
ENDIF

IF (LLNEED_RS1) THEN
  IF (ALLOCATED (ZPREHYD1H)) DEALLOCATE (ZPREHYD1H)
  IF (ALLOCATED (ZPREHYD1F)) DEALLOCATE (ZPREHYD1F)
  IF (ALLOCATED (ZDELP1))    DEALLOCATE (ZDELP1)
  IF (ALLOCATED (ZRDELP1))   DEALLOCATE (ZRDELP1)
  IF (ALLOCATED (ZLNPR1))    DEALLOCATE (ZLNPR1)
  IF (ALLOCATED (ZALPH1))    DEALLOCATE (ZALPH1)
  IF (ALLOCATED (ZRTGR1))    DEALLOCATE (ZRTGR1)
  IF (ALLOCATED (ZRPRE1))    DEALLOCATE (ZRPRE1)
  IF (ALLOCATED (ZRPP1))     DEALLOCATE (ZRPP1)
  IF (ALLOCATED (ZVCRSSA1F)) DEALLOCATE (ZVCRSSA1F)
  IF (ALLOCATED (ZVCRSSA1H)) DEALLOCATE (ZVCRSSA1H)
  IF (ALLOCATED (ZVCASRS1F)) DEALLOCATE (ZVCASRS1F)
  IF (ALLOCATED (ZVCASRS1H)) DEALLOCATE (ZVCASRS1H)
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAPINEB',1,ZHOOK_HANDLE)
END SUBROUTINE LAPINEB
