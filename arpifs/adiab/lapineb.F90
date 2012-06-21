SUBROUTINE LAPINEB( &
 ! --- INPUT ------------------------------------------------------------------
 & CDCONF,LDFULLIMP &
 &,KSTART,KPROF,KASLB1,KPROMA,KPROMVC,KFLDN,KFLDX &
 &,KBUF,LDSLPHY &
 &,PCOLON,PSILON,PGM,PGEMU,PGSQM2,PGECLO,PGESLO &
 &,PGNORDL,PGNORDM,POMVRL,POMVRM,PINDX,PINDY &
 &,POROGL_RE,POROGM_RE &
 &,KL0,KLH0,PDLO &
 &,PDLAT,PCLA,KLEV,PDVER,PVINTW &
 &,PVDERW,PHVW &
 &,KL0H,PDLOH,PDLATH,PCLAH,PDVERH,PVINTWH &
 &,PB2VCVWEI &
 &,PURL9,PVRL9 &
 &,PX9 &
 &,PUL9,PVL9,PTL9,PQL9 &
 &,PO3L9,PLL9,PIL9,PAL9 &
 &,PSVL9,PCL9,PVWVL9,PSVDAUXL9,PSPDL9,PYL9 &
 !-------- PC_NOTR arrays (jv, 03/2002) ---
 &,PCUL9  ,PCVL9  ,PCTL9 &
 &,PCSPDL9,PCVWVL9,PCSPL9 &
 !-----------------------------------------
 &,PVCRSSAL9 &
 &,PUL0,PVL0,PTL0,PVWVL0,PSPDL0 &
 &,PULP9,PVLP9,PTLP9,PQLP9,PO3LP9,PLLP9,PILP9,PALP9 &
 &,PUF,PVF &
 ! --- INPUT/OUTPUT -----------------------------------------------------------
 &,KVSEPC,KVSEPL &
 &,PCOSCO,PSINCO,PSINLA,PCOPHI &
 &,PUT1,PVT1,PTT1,PQT1 &
 &,PO3T1,PLT1,PIT1,PAT1,PSVT1 &
 &,PVWVT1,PSVDAUXT1,PSPDT1,PSPT1,PYT1 &
 !-------- PC_NOTR arrays (jv, 03/2002) ---
 &,PCUT1  ,PCVT1  ,PCTT1 &
 &,PCSPDT1,PCVWVT1,PCSPT1 &
 !-----------------------------------------
 &,PVWVSI &
 ! --- OUTPUT -----------------------------------------------------------------
 &,PQX,PQY &
 &,PDP9,PU9,PV9,PT9,PQ9 &
 &,PO39,PL9,PI9,PA9,PC9 &
 &,PUP9,PVP9,PTP9,PQP9,PO3P9,PLP9,PIP9,PAP9 &
 ! --- INPUT-TEST -------------------------------------------------------------
 &,CDLOCK)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGUNG   ,NDGUXG   ,NDLUNG   ,NDLUXG   ,&
            &NSLEVW   ,NFLEVG   ,NFPASS   ,&
            &LGPO3    ,LGPL     ,LGPI     ,LGPA     ,&
            &LSPQ     ,LSPO3    ,LSPL     ,LSPI     ,LSPA
USE YOMCT0   , ONLY : LNHDYN   ,LRPLANE   ,LVERCOR  ,LPC_OLD, LPC_NOTR
USE YOMCT3   , ONLY : NSTEP
USE YOMDYNA  , ONLY : LGWADV   ,NVDVAR
USE YOMDYN   , ONLY : NVLAG    ,NWLAG     ,NTLAG    ,NSPDLAG  ,NSVDLAG  ,&
            &LADVFW   ,LADVAMV  ,LADVF    ,&
            &LQMW     ,LQMHW    ,LQMT     ,LQMHT    ,LQMP     ,&
            &LQMHP    ,LQMQ     ,LQMHQ    ,LQMV     ,LQMHV    ,&
            &LQMPD    ,LQMHPD   ,LQMVD    ,LQMHVD   ,&
            &L2TLFF   ,LHVSV    ,LHVO3    ,RW2TLFF  ,SIDPHI
USE YOMCST   , ONLY : RPI      ,ROMEGA   ,RA
USE YOMGEM   , ONLY : VETAH    ,VDELB    ,VETAF    ,VRDETAH  ,&
            &NSTTYP   ,RMUCEN   ,RLOCEN   ,RSTRET   ,&
            &RC2P1    ,RC2M1    ,VBH      ,VAH      ,VC
USE YEMGEO   , ONLY : EDELX    ,EDELY
USE YOMRIP   , ONLY : RTDT
USE YOMCVER  , ONLY : LVERTFE
USE YOEPHY   , ONLY : LEPHYS   ,LAGPHY
USE YOMPHY   , ONLY : LMPHYS
USE YOMSEP   , ONLY : LFINDVSEP
USE YOMFIMP  , ONLY : LFULLIMP_A2  ,BCOR
USE YOMPHY2  , ONLY : TSPHY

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
!          LDFULLIMP   - predictor/corrector activated
!          KSTART      - first element of arrays where
!                        computations are performed.
!          KPROF       - depth of work.
!          KASLB1      - horizontal dimension for semi-Lagrangian buffer.
!          KPROMA      - horizontal dimension.
!          KPROMVC     - horizontal dim. for arrays used only if "lvercor=T".
!          KFLDN       - number of the first field for semi-lag variables.
!          KFLDX       - number of the last field for semi-lag variables.
!          KBUF        - number of buffers.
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
!          PQL9        - Quantity to interpolate at O in humidity eqn.
!          PO3L9       - Quantity to interpolate at O in "O3"-eqn.
!          PLL9        - Quantity to interpolate at O in "ql"-eqn.
!          PIL9        - Quantity to interpolate at O in "qi"-eqn.
!          PAL9        - Quantity to interpolate at O in "qa"-eqn.
!          PSVL9       - Quantity to interpolate at O in
!                        passive scalars equations.
!          PCL9        - 3D quantity to interpolate at O in continuity eqn.
!          PVWVL9      - 3D quantity to interpolate at O in "vwv" equation.
!          PSVDAUXL9   - 3D quantity to interpolate at O in auxiliary
!                        vert.div. equation (if NVDVAR=4).
!          PSPDL9      - 3D quantity to interpolate at O in press.dep. eqn.
!          PYL9        - 3D quantity to interpolate at O in the Y-term.
!          PC[X]L9     - 3D quantity to interpolate at O in PC_NOTR scheme
!          PVCRSSAL9   - "rs/a" to interpolate at O.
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
!          PQLP9       - additional quantity in q eqn for split physics
!                        to be interpolated at O (if LDSLPHY=.T. only).
!          PO3LP9      - additional quantity in ozone eqn for split physics
!                        to be interpolated at O (if LDSLPHY=.T. only).
!          PLLP9       - additional quantity in ql eqn for split physics
!                        to be interpolated at O (if LDSLPHY=.T. only).
!          PILP9       - additional quantity in qi eqn for split physics
!                        to be interpolated at O (if LDSLPHY=.T. only).
!          PALP9       - additional quantity in qa eqn for split physics
!                        to be interpolated at O (if LDSLPHY=.T. only).
!          PUF         - U-comp of "(a/rs)*wind" at the medium point necessary
!                        to find the positions of the medium and origin points,
!                        in a local repere linked to computational sphere.
!                        Used in this routine for l2tlff=T.
!          PVF         - V-comp of "(a/rs)*wind" at the medium point necessary
!                        to find the positions of the medium and origin points,
!                        in a local repere linked to computational sphere.
!                        Used in this routine for l2tlff=T.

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
!          PQT1        - t+dt humidity.
!          PO3T1       - t+dt ozone mixing ratio "O3".
!          PLT1        - t+dt cloud liquid water "ql".
!          PIT1        - t+dt cloud ice "qi".
!          PAT1        - t+dt cloudiness "qa".
!          PSVT1       - t+dt passive scalars.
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
!          PDP9        - Interpolated 2D term at O for continuity equation.
!          PU9         - Interpolated quantity at O in the U-wind eqn.
!          PV9         - Interpolated quantity at O in the V-wind eqn.
!          PT9         - Interpolated quantity at O in the temperature eqn.
!          PQ9         - Interpolated quantity at O in the humidity eqn.
!          PO39        - Interpolated quantity at O in the "O3" eqn.
!          PL9         - Interpolated quantity at O in the "ql" eqn.
!          PI9         - Interpolated quantity at O in the "qi" eqn.
!          PA9         - Interpolated quantity at O in the "qa" eqn.
!          PC9         - Interpolated 3D quantity at O in the cont. eqn.
!          PUP9        - Interpolated quantity at O in U-wind eqn
!                        for split physics (if LDSLPHY=.T. only).
!          PVP9        - Interpolated quantity at O in V-wind eqn
!                        for split physics (if LDSLPHY=.T. only).
!          PTP9        - Interpolated quantity at O in T eqn
!                        for split physics (if LDSLPHY=.T. only).
!          PQP9        - Interpolated quantity at O in q eqn
!                        for split physics (if LDSLPHY=.T. only).
!          PO3P9       - Interpolated quantity at O in ozone eqn
!                        for split physics (if LDSLPHY=.T. only).
!          PLP9        - Interpolated quantity at O in ql eqn
!                        for split physics (if LDSLPHY=.T. only).
!          PIP9        - Interpolated quantity at O in qi eqn
!                        for split physics (if LDSLPHY=.T. only).
!          PAP9        - Interpolated quantity at O in qa eqn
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
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


! * INPUT:
CHARACTER*1,INTENT(IN)    :: CDCONF
LOGICAL,INTENT(IN)        :: LDFULLIMP
INTEGER_M,INTENT(IN)      :: KSTART
INTEGER_M,INTENT(IN)      :: KPROF
INTEGER_M,INTENT(IN)      :: KASLB1
INTEGER_M,INTENT(IN)      :: KPROMA
INTEGER_M,INTENT(IN)      :: KPROMVC
INTEGER_M,INTENT(IN)      :: KFLDN
INTEGER_M,INTENT(IN)      :: KFLDX
INTEGER_M,INTENT(IN)      :: KBUF
LOGICAL,INTENT(IN)        :: LDSLPHY
REAL_B,INTENT(IN)         :: PCOLON(KPROMA)
REAL_B,INTENT(IN)         :: PSILON(KPROMA)
REAL_B,INTENT(IN)         :: PGM(KPROMA)
REAL_B,INTENT(IN)         :: PGEMU(KPROMA)
REAL_B,INTENT(IN)         :: PGSQM2(KPROMA)
REAL_B,INTENT(IN)         :: PGECLO(KPROMA)
REAL_B,INTENT(IN)         :: PGESLO(KPROMA)
REAL_B,INTENT(IN)         :: PGNORDL(KPROMA)
REAL_B,INTENT(IN)         :: PGNORDM(KPROMA)
REAL_B,INTENT(IN)         :: POMVRL(KPROMA)
REAL_B,INTENT(IN)         :: POMVRM(KPROMA)
REAL_B,INTENT(IN)         :: PINDX(KPROMA)
REAL_B,INTENT(IN)         :: PINDY(KPROMA)
REAL_B,INTENT(IN)         :: POROGL_RE(KPROMA)
REAL_B,INTENT(IN)         :: POROGM_RE(KPROMA)
INTEGER_M,INTENT(IN)      :: KL0(KPROMA,NFLEVG,0:3)
INTEGER_M,INTENT(IN)      :: KLH0(KPROMA,NFLEVG,0:3)
REAL_B,INTENT(IN)         :: PDLO(KPROMA,NFLEVG,0:3)
REAL_B,INTENT(IN)         :: PDLAT(KPROMA,NFLEVG)
REAL_B,INTENT(IN)         :: PCLA(KPROMA,NFLEVG,2:4)
INTEGER_M,INTENT(IN)      :: KLEV(KPROMA,NFLEVG)
REAL_B,INTENT(IN)         :: PDVER(KPROMA,NFLEVG)
REAL_B,INTENT(IN)         :: PVINTW(KPROMA,NFLEVG,2:4)
REAL_B,INTENT(IN)         :: PVDERW(KPROMA,NFLEVG,2,2)
REAL_B,INTENT(IN)         :: PHVW(KPROMA,NFLEVG,4)
INTEGER_M,INTENT(IN)      :: KL0H(KPROMA,0:NFLEVG,0:3)
REAL_B,INTENT(IN)         :: PDLOH(KPROMA,0:NFLEVG,0:3)
REAL_B,INTENT(IN)         :: PDLATH(KPROMA,0:NFLEVG)
REAL_B,INTENT(IN)         :: PCLAH(KPROMA,0:NFLEVG,2:4)
REAL_B,INTENT(IN)         :: PDVERH(KPROMA,0:NFLEVG)
REAL_B,INTENT(IN)         :: PVINTWH(KPROMA,0:NFLEVG,2:4)
REAL_B,INTENT(IN)         :: PB2VCVWEI(KPROMVC,NFLEVG)
REAL_B,INTENT(IN)         :: PURL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PVRL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PX9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PUL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PVL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PTL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PQL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PO3L9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PLL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PIL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PAL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PSVL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PCL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PVWVL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PSVDAUXL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PSPDL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PYL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PCUL9  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PCVL9  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PCTL9  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PCSPDL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PCVWVL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PCSPL9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PVCRSSAL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PUL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PVL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PTL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PVWVL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PSPDL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PULP9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PVLP9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PTLP9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PQLP9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PO3LP9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PLLP9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PILP9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PALP9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PUF(KPROMA,NFLEVG)
REAL_B,INTENT(IN)         :: PVF(KPROMA,NFLEVG)

! * INPUT/OUTPUT:
INTEGER_M,INTENT(INOUT)   :: KVSEPC
INTEGER_M,INTENT(INOUT)   :: KVSEPL
REAL_B,INTENT(INOUT)      :: PCOSCO(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)      :: PSINCO(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)      :: PSINLA(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)      :: PCOPHI(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)      :: PUT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)      :: PVT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)      :: PTT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)      :: PQT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)      :: PO3T1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)      :: PLT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)      :: PIT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)      :: PAT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)      :: PSVT1(KPROMA,NFLEVG,NFPASS)
REAL_B,INTENT(INOUT)      :: PVWVT1(KPROMA,NSLEVW:NFLEVG)
REAL_B,INTENT(INOUT)      :: PSVDAUXT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)      :: PSPDT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)      :: PSPT1(KPROMA)
REAL_B,INTENT(INOUT)      :: PYT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)      :: PCUT1  (KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)      :: PCVT1  (KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)      :: PCTT1  (KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)      :: PCSPDT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)      :: PCVWVT1(KPROMA,NSLEVW:NFLEVG)
REAL_B,INTENT(INOUT)      :: PCSPT1 (KPROMA)
REAL_B,INTENT(INOUT)      :: PVWVSI(KPROMA,NSLEVW:NFLEVG)

! * OUTPUT:
REAL_B,INTENT(OUT)        :: PQX(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)        :: PQY(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)        :: PDP9(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)        :: PU9(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)        :: PV9(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)        :: PT9(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)        :: PQ9(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)        :: PO39(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)        :: PL9(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)        :: PI9(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)        :: PA9(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)        :: PC9(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)        :: PUP9(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)        :: PVP9(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)        :: PTP9(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)        :: PQP9(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)        :: PO3P9(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)        :: PLP9(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)        :: PIP9(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)        :: PAP9(KPROMA,NFLEVG)

! * INPUT-TEST:
CHARACTER*7,INTENT(IN)    :: CDLOCK

!     ------------------------------------------------------------------

! * LOCAL INTEGER:
INTEGER_M :: IHVIO
INTEGER_M :: JLEV
INTEGER_M :: JROF

! * LOCAL LOGICAL:
LOGICAL :: LL2TLFFO
LOGICAL :: LLADJO
LOGICAL :: LLADVO3
LOGICAL :: LLADVA
LOGICAL :: LLADVI
LOGICAL :: LLADVL
LOGICAL :: LLCOMPUTE_OMVAK_O
LOGICAL :: LLFULLIMP
LOGICAL :: LLHVSV
LOGICAL :: LLHVO3
LOGICAL :: LLNEED_RS1 ! T: rs(t+dt) is needed.

! * LOCAL REAL ARRAYS:
! * interpolated quantities arrays.
REAL_B :: ZUT1(KPROMA,NFLEVG)
REAL_B :: ZVT1(KPROMA,NFLEVG)
REAL_B :: ZSV9(KPROMA,NFLEVG,NFPASS)
REAL_B :: ZUZ9(KPROMA,NFLEVG)
REAL_B :: ZVZ9(KPROMA,NFLEVG)
REAL_B :: ZSPT1(KPROMA,NFLEVG), ZSPTO(KPROMA,NFLEVG+1)
REAL_B :: ZVCRSSA9(KPROMVC,NFLEVG)
! * interpolated quantities arrays for NH:
REAL_B,ALLOCATABLE :: ZVWV9(:,:), ZSVDAUX9(:,:), ZSPD9(:,:), ZY9(:,:)
! * PC_NOTR iterative scheme arrays (jv, 03/2002)
REAL_B,ALLOCATABLE :: ZCU9  (:,:), ZCV9(:,:)  , ZCT9(:,:)
REAL_B,ALLOCATABLE :: ZCSPD9(:,:), ZCVWV9(:,:), ZCSP9(:,:)
! * interpolated quantities for physics tendencies:
REAL_B ,ALLOCATABLE :: ZUP9(:,:), ZVP9(:,:)
REAL_B ,ALLOCATABLE :: ZTP9(:,:), ZQP9(:,:)
REAL_B ,ALLOCATABLE :: ZLP9(:,:), ZIP9(:,:)
REAL_B ,ALLOCATABLE :: ZAP9(:,:)
REAL_B ,ALLOCATABLE :: ZQ(:,:)
! * t+dt quantities used only if lvercor=.true.:
REAL_B,ALLOCATABLE :: ZPREHYD1H(:,:)    ! "prehyd" on interlayers.
REAL_B,ALLOCATABLE :: ZPREHYD1F(:,:)    ! "prehyd" on layers.
REAL_B,ALLOCATABLE :: ZDELP1(:,:)       ! "delta prehyd" on layers.
REAL_B,ALLOCATABLE :: ZRDELP1(:,:)      ! "1/(delta prehyd)" on layers.
REAL_B,ALLOCATABLE :: ZLNPR1(:,:)       ! "delta" on layers.
REAL_B,ALLOCATABLE :: ZALPH1(:,:)       ! "alpha" on layers.
REAL_B,ALLOCATABLE :: ZRTGR1(:,:)       ! pressure gradient term on layers.
REAL_B,ALLOCATABLE :: ZRPRE1(:,:)       ! "1/prehyd" on layers.
REAL_B,ALLOCATABLE :: ZRPP1(:,:)        ! "1/(prehyd[lbar]*prehyd[lbar-1])".
REAL_B,ALLOCATABLE :: ZVCRSSA1F(:,:)    ! "rs/a" on layers.
REAL_B,ALLOCATABLE :: ZVCRSSA1H(:,:)    ! "rs/a" on interlayers.
REAL_B,ALLOCATABLE :: ZVCASRS1F(:,:)    ! "a/rs" on layers.
REAL_B,ALLOCATABLE :: ZVCASRS1H(:,:)    ! "a/rs" on interlayers.
! * rssavnabla(orog) used only for NH model with lgwadv=true:
REAL_B,ALLOCATABLE :: ZOROGL_SR(:)
REAL_B,ALLOCATABLE :: ZOROGM_SR(:)
! * used only for NH model with lgwadv=true:
REAL_B,ALLOCATABLE :: ZSVDT1(:,:)
REAL_B,ALLOCATABLE :: ZD3Y1(:,:)
! * other quantities (declared in alphabetical order).
REAL_B :: ZGMDTX(KPROMA)
REAL_B :: ZGMDTY(KPROMA)
REAL_B :: ZINEZV(KPROMA)
REAL_B :: ZLAT(KPROMA,NFLEVG)
REAL_B :: ZLON(KPROMA,NFLEVG)
REAL_B :: ZVWEI(KPROMA,NFLEVG)          ! weight for vertical integrations.

! * LOCAL REAL SCALARS:
REAL_B :: ZCOPHI
REAL_B :: ZDEPI
REAL_B :: ZDGUN
REAL_B :: ZDGUX
REAL_B :: ZDLUN
REAL_B :: ZDLUX
REAL_B :: ZDSTRET
REAL_B :: ZPHI
REAL_B :: ZPP
REAL_B :: ZPP1
REAL_B :: ZPP9
REAL_B :: ZQQ
REAL_B :: ZQQ1
REAL_B :: ZQQ9
REAL_B :: ZSINX
REAL_B :: ZTXO
REAL_B :: ZTYO

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LAPINEB') CALL ABOR1('LAPINEB: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    PRELIMINAR ALLOCATIONS AND INITIALISATIONS:
!              -------------------------------------------

LLFULLIMP=(LDFULLIMP.AND.CDCONF=='T')
LLNEED_RS1=LVERCOR.AND.(LADVF.OR.LADVFW)

ZDEPI=_TWO_*RPI

ZDSTRET=_TWO_*RSTRET

IF(LNHDYN) THEN
  ALLOCATE (ZSPD9(KPROMA,NFLEVG))
  ALLOCATE (ZVWV9(KPROMA,NSLEVW:NFLEVG))
  IF (NVDVAR == 4) ALLOCATE (ZSVDAUX9(KPROMA,NFLEVG))
ENDIF

IF( LNHDYN.AND.LPC_OLD )THEN
  ALLOCATE (ZY9(KPROMA,NFLEVG))
  ZY9(:,:) = _ZERO_
ELSEIF( LPC_NOTR )THEN
  ALLOCATE (ZCU9  (KPROMA,NFLEVG))
  ZCU9(:,:) = _ZERO_
  ALLOCATE (ZCV9  (KPROMA,NFLEVG))
  ZCV9(:,:) = _ZERO_
  ALLOCATE (ZCT9  (KPROMA,NFLEVG))
  ZCT9(:,:) = _ZERO_
  ALLOCATE (ZCSP9 (KPROMA,NFLEVG))
  ZCSP9(:,:) = _ZERO_
  IF( LNHDYN )THEN
    ALLOCATE (ZCSPD9(KPROMA,NFLEVG))
    ZCSPD9(:,:) = _ZERO_
    ALLOCATE (ZCVWV9(KPROMA,NSLEVW:NFLEVG))
    ZCVWV9(:,:) = _ZERO_
  ENDIF
ENDIF

IF( LDSLPHY ) THEN
  ALLOCATE (ZUP9(KPROMA,NFLEVG))
  ALLOCATE (ZVP9(KPROMA,NFLEVG))
  ZUP9(:,:)=_ZERO_
  ZVP9(:,:)=_ZERO_
ENDIF

IF( LFULLIMP_A2 ) THEN
  ALLOCATE (ZUP9(KPROMA,NFLEVG))
  ALLOCATE (ZVP9(KPROMA,NFLEVG))
  ZUP9(:,:)=_ZERO_
  ZVP9(:,:)=_ZERO_
  ALLOCATE (ZTP9(KPROMA,NFLEVG))
  ALLOCATE (ZQP9(KPROMA,NFLEVG))
  ALLOCATE (ZLP9(KPROMA,NFLEVG))
  ALLOCATE (ZIP9(KPROMA,NFLEVG))
  ALLOCATE (ZAP9(KPROMA,NFLEVG))
  ALLOCATE (ZQ(KPROMA,NFLEVG))
ENDIF

IF(LLFULLIMP)THEN
  ALLOCATE (ZUP9(KPROMA,NFLEVG))
  ALLOCATE (ZVP9(KPROMA,NFLEVG))
  ZUP9(:,:)=_ZERO_
  ZVP9(:,:)=_ZERO_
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

LLADVO3=.FALSE.
IF(LSPO3.OR.LGPO3) LLADVO3=.TRUE.
LLADVL=.FALSE.
LLADVI=.FALSE.
LLADVA=.FALSE.
IF(LADVAMV) THEN
  IF(LSPL.OR.LGPL) LLADVL=.TRUE.
  IF(LSPI.OR.LGPI) LLADVI=.TRUE.
  IF(LSPA.OR.LGPA) LLADVA=.TRUE.
ENDIF

LLHVO3=LLADVO3.AND.LHVO3
LLHVSV=(NFPASS > 0).AND.LHVSV
IF (LLHVO3.OR.LLHVSV) THEN
  IHVIO=1
ELSE
  IHVIO=0
ENDIF

LL2TLFFO=L2TLFF.AND.(LMPHYS.OR.LEPHYS).AND.(.NOT.LAGPHY)

LLADJO=.FALSE.      ! tells LAINOR it's being called from LAPINE 

IF(LRPLANE) THEN
  ZDLUN=REAL(NDLUNG,JPRB)
  ZDLUX=REAL(NDLUXG,JPRB)
  ZDGUN=REAL(NDGUNG,JPRB)
  ZDGUX=REAL(NDGUXG,JPRB)
  DO JROF = KSTART, KPROF
    ZGMDTX (JROF)=_HALF_*PGM(JROF)*RTDT/EDELX
    ZGMDTY (JROF)=_HALF_*PGM(JROF)*RTDT/EDELY
    ZINEZV(JROF)=MAX(_ZERO_,SIGN(_ONE_,(PINDX(JROF)-ZDLUN)*&
     &(ZDLUX-PINDX(JROF))))*&
     &MAX(_ZERO_,SIGN(_ONE_,(PINDY(JROF)-ZDGUN)*(ZDGUX-PINDY(JROF))))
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
!              FOR CASE LFULLIMP_A2=.FALSE.
!              ------------------------------------------------------

IF (.NOT.LFULLIMP_A2) THEN

!        2.1   INTERPOLATIONS.

  ! * Layer quantities:
  CALL LAINOR(CDCONF,LDFULLIMP &
   &,KASLB1,KPROMA,KPROMVC &
   &,KSTART,KPROF,NFLEVG,KFLDN,KFLDX &
   &,IHVIO,LHVSV,LHVO3,LFINDVSEP,LLADJO &
   &,LVERCOR,LADVFW &
   &,NFPASS,KBUF &
   &,NVLAG,NWLAG,NTLAG,NSVDLAG,NSPDLAG &
   &,LRPLANE,LNHDYN &
   &,LQMW,LQMHW,LQMT,LQMHT,LQMP,LQMHP,LQMQ,LQMHQ &
   &,LQMV,LQMHV,LQMVD,LQMHVD,LQMPD,LQMHPD &
   &,LDSLPHY,LLADVO3,LLADVL,LLADVI,LLADVA,LL2TLFFO &
   &,PURL9,PVRL9 &
   &,PUL9,PVL9,PUL0,PVL0,PTL9,PTL0,PQL9 &
   &,PO3L9,PLL9,PIL9,PAL9,PSVL9,PCL9,PX9 &
   &,PVWVL9,PVWVL0,PSVDAUXL9,PSPDL9,PSPDL0,PYL9 &
   !-------- PC_NOTR arrays (jv, 03/2002) ---
   &,PCUL9  , PCVL9  ,PCTL9  &
   &,PCSPDL9, PCVWVL9,PCSPL9 &
   !-----------------------------------------
   &,PVCRSSAL9 &
   &,PULP9,PVLP9,PTLP9,PQLP9,PO3LP9,PLLP9,PILP9,PALP9 &
   &,NSTTYP,ZDSTRET,RC2M1,RC2P1,RPI,ZDEPI &
   &,RLOCEN,RMUCEN &
   &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
   &,PCOSCO,PSINCO,PSINLA,PCOPHI &
   &,KL0,KLH0,PDLO &
   &,PDLAT,PCLA,KLEV,PDVER,PVINTW,PVDERW,PHVW &
   &,KVSEPC,KVSEPL &
   &,ZLON,ZLAT &
   &,PQX,PQY &
   &,PDP9,PU9,PV9,PT9,PQ9 &
   &,PO39,PL9,PI9,PA9,ZSV9,PC9,ZVWV9,ZSVDAUX9,ZSPD9,ZY9 &
   !-------- PC_NOTR arrays (jv, 03/2002) ---
   &,ZCU9  , ZCV9  ,ZCT9 &
   &,ZCSPD9, ZCVWV9,ZCSP9 &
   !-----------------------------------------
   &,ZVCRSSA9 &
   &,ZUZ9,ZVZ9 &
   &,ZUP9,ZVP9,PTP9,PQP9,PO3P9,PLP9,PIP9,PAP9 &
   &,'LAINOR')

  ! * Interlayer quantities:
  IF (LNHDYN.AND.LGWADV) THEN
    CALL LAINORH( &
     ! --- INPUT --------------------------------------------------------------
     & KASLB1,KPROMA,KSTART,KPROF,NFLEVG,KFLDN,KFLDX,KBUF &
     &,NSVDLAG,LQMVD,LQMHVD &
     &,PVWVL9,PVWVL0 &
     &,KL0H,PDLOH,PDLATH,PCLAH,PDVERH,PVINTWH &
     ! --- OUTPUT -------------------------------------------------------------
     &,ZVWV9 &
     ! --- INPUT-TEST ---------------------------------------------------------
     &,'LAINORH')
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
       &(PDP9(KSTART:KPROF,JLEV)+PC9(KSTART:KPROF,JLEV))
    ENDDO

  ELSEIF (NVLAG == 3.OR.NVLAG == 4) THEN
    IF(LVERTFE) THEN
!     * valid only for lvercor=.F.!!!
      DO JLEV=1,NFLEVG
        ZSPT1(KSTART:KPROF,JLEV)=VDELB(JLEV)*VRDETAH(JLEV)&
         &*(PDP9(KSTART:KPROF,JLEV)+PC9(KSTART:KPROF,JLEV))
      ENDDO
      CALL VERINT(KPROMA,KSTART,KPROF,NFLEVG,ZSPT1,ZSPTO,0)
      PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)+ZSPTO(KSTART:KPROF,NFLEVG+1)
    ELSE
      DO JLEV=1,NFLEVG
        PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)+ZVWEI(KSTART:KPROF,JLEV)*&
         &(PDP9(KSTART:KPROF,JLEV)+PC9(KSTART:KPROF,JLEV))
      ENDDO
    ENDIF
  ENDIF

!        2.2.2 COMPUTE "rs/a" AT t+dt.

  IF (LLNEED_RS1) THEN
!   * compute "prehyds"(t+dt):
    DO JROF=KSTART,KPROF
      ZPREHYD1H(JROF,NFLEVG)=EXP(PSPT1(JROF))
    ENDDO
!   * compute "prehyd"(t+dt) on interlayers:
    CALL GPPREH(KPROMVC,KSTART,KPROF,NFLEVG,VAH,VBH,ZPREHYD1H)
!   * compute "prehyd"(t+dt) on layers:
    CALL GPXYB(KPROMVC,KSTART,KPROF,NFLEVG,VDELB,VC &
     & ,ZPREHYD1H,ZDELP1(1,1),ZRDELP1,ZLNPR1,ZALPH1,ZRTGR1,ZRPRE1,ZRPP1)
    CALL GPPREF(KPROMVC,KSTART,KPROF,NFLEVG,VAH,VBH,ZALPH1,ZPREHYD1H,ZPREHYD1F)
!   * compute "rs/a"(t+dt) on layers:
!     (actually only 'ZVCRSSA1F' and 'ZVCASRS1F' are useful).
    CALL GPVCRS(KPROMVC,KSTART,KPROF,NFLEVG &
     & ,ZPREHYD1F,ZPREHYD1H,ZVCRSSA1F,ZVCRSSA1H,ZVCASRS1F,ZVCASRS1H &
     & ,'GPVCRS')
  ENDIF

!*       2.3   ADD QUANTITIES INTERPOLATED AT THE ORIGIN
!              POINTS TO ARRAYS P(X)T1 FOR EQUATIONS OTHER THAN
!              CONTINUITY EQUATION.

!        2.3.1a ADD GENERAL CONTRIBUTIONS IN P[X]T1.

  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      ZPP=PQX(JROF,JLEV)*PGNORDM(JROF)-PQY(JROF,JLEV)*PGNORDL(JROF)
      ZQQ=PQY(JROF,JLEV)*PGNORDM(JROF)+PQX(JROF,JLEV)*PGNORDL(JROF)
      PUT1(JROF,JLEV)=PUT1(JROF,JLEV)+ZPP*PU9(JROF,JLEV)+ZQQ*PV9(JROF,JLEV)
      PVT1(JROF,JLEV)=PVT1(JROF,JLEV)-ZQQ*PU9(JROF,JLEV)+ZPP*PV9(JROF,JLEV)
      IF( LDSLPHY ) THEN
        PUP9(JROF,JLEV)=ZPP*ZUP9(JROF,JLEV)+ZQQ*ZVP9(JROF,JLEV)
        PVP9(JROF,JLEV)=-ZQQ*ZUP9(JROF,JLEV)+ZPP*ZVP9(JROF,JLEV)
      ENDIF
      IF(LLFULLIMP)THEN
        PUP9(JROF,JLEV)=ZPP*ZUP9(JROF,JLEV)+ZQQ*ZVP9(JROF,JLEV)
        PVP9(JROF,JLEV)=-ZQQ*ZUP9(JROF,JLEV)+ZPP*ZVP9(JROF,JLEV)
      ENDIF
    ENDDO
  ENDDO

  PTT1(KSTART:KPROF,1:NFLEVG)=PTT1(KSTART:KPROF,1:NFLEVG) &
   &+PT9(KSTART:KPROF,1:NFLEVG)
  PQT1(KSTART:KPROF,1:NFLEVG)=PQT1(KSTART:KPROF,1:NFLEVG) &
   &+PQ9(KSTART:KPROF,1:NFLEVG)
  IF(LLADVO3) THEN
    PO3T1(KSTART:KPROF,1:NFLEVG)=PO3T1(KSTART:KPROF,1:NFLEVG) &
     &+PO39(KSTART:KPROF,1:NFLEVG)
  ENDIF
  IF(LLADVL) THEN
    PLT1(KSTART:KPROF,1:NFLEVG)=PLT1(KSTART:KPROF,1:NFLEVG) &
     &+PL9(KSTART:KPROF,1:NFLEVG)
  ENDIF
  IF(LLADVI) THEN
    PIT1(KSTART:KPROF,1:NFLEVG)=PIT1(KSTART:KPROF,1:NFLEVG) &
     &+PI9(KSTART:KPROF,1:NFLEVG)
  ENDIF
  IF(LLADVA) THEN
    PAT1(KSTART:KPROF,1:NFLEVG)=&
     &PAT1(KSTART:KPROF,1:NFLEVG)+PA9(KSTART:KPROF,1:NFLEVG)
  ENDIF

  IF(LNHDYN) THEN
    PVWVT1(KSTART:KPROF,NSLEVW:NFLEVG)=PVWVT1(KSTART:KPROF,NSLEVW:NFLEVG) &
     &+ZVWV9(KSTART:KPROF,NSLEVW:NFLEVG)
    IF (NVDVAR == 4) THEN
      PSVDAUXT1(KSTART:KPROF,1:NFLEVG)=PSVDAUXT1(KSTART:KPROF,1:NFLEVG) &
       &+ZSVDAUX9(KSTART:KPROF,1:NFLEVG)
    ENDIF
    PSPDT1(KSTART:KPROF,1:NFLEVG)=PSPDT1(KSTART:KPROF,1:NFLEVG) &
     &+ZSPD9(KSTART:KPROF,1:NFLEVG)
  ENDIF

  PSVT1(KSTART:KPROF,1:NFLEVG,1:NFPASS)=&
   &PSVT1(KSTART:KPROF,1:NFLEVG,1:NFPASS)+ZSV9(KSTART:KPROF,1:NFLEVG,1:NFPASS)

!        2.3.1b ADD GENERAL CONTRIBUTIONS IN PC[X]T1 or PYT1.

  IF(LNHDYN.AND.LPC_OLD)THEN
    PYT1(KSTART:KPROF,1:NFLEVG)=&
     &PYT1(KSTART:KPROF,1:NFLEVG)+ZY9(KSTART:KPROF,1:NFLEVG)
  ELSEIF( LPC_NOTR )THEN

    PCUT1(KSTART:KPROF,1:NFLEVG)=&
     &PCUT1(KSTART:KPROF,1:NFLEVG)+ZCU9(KSTART:KPROF,1:NFLEVG)

    PCVT1(KSTART:KPROF,1:NFLEVG)=&
     &PCVT1(KSTART:KPROF,1:NFLEVG)+ZCV9(KSTART:KPROF,1:NFLEVG)

    PCTT1(KSTART:KPROF,1:NFLEVG)=&
     &PCTT1(KSTART:KPROF,1:NFLEVG)+ZCT9(KSTART:KPROF,1:NFLEVG)

    IF( LNHDYN )THEN
      PCSPDT1(KSTART:KPROF,1:NFLEVG)=&
       &PCSPDT1(KSTART:KPROF,1:NFLEVG)+ZCSPD9(KSTART:KPROF,1:NFLEVG)
      PCVWVT1(KSTART:KPROF,NSLEVW:NFLEVG)=&
       &PCVWVT1(KSTART:KPROF,NSLEVW:NFLEVG)+ZCVWV9(KSTART:KPROF,NSLEVW:NFLEVG)
    ENDIF

    DO JLEV=1,NFLEVG
      PCSPT1(KSTART:KPROF)=&
       &PCSPT1(KSTART:KPROF)+ZVWEI(KSTART:KPROF,JLEV)*ZCSP9(KSTART:KPROF,JLEV)
    ENDDO

  ENDIF

!        2.3.2 SPECIAL TREATMENT OF CORIOLIS TERM:

  LLCOMPUTE_OMVAK_O= &
   & (((.NOT.LVERCOR).AND.LADVF).OR.(LVERCOR.AND.(LADVF.OR.LADVFW)))

  IF (LLCOMPUTE_OMVAK_O) THEN
!   * Analytical computation of "2 Omega wedge a k" at "O":
    IF (LRPLANE) THEN
!     * calculation of LACONE done already in ELARCHE -> results are in
!       zlon, zlat tables.
      PU9(KSTART:KPROF,1:NFLEVG)=ZLON(KSTART:KPROF,1:NFLEVG)
      PV9(KSTART:KPROF,1:NFLEVG)=ZLAT(KSTART:KPROF,1:NFLEVG)
    ELSE
      CALL LACONE(KPROMA,KSTART,KPROF,NFLEVG,NSTTYP &
       &,ROMEGA,ZDSTRET,RC2M1,RC2P1,RMUCEN,RA,RPI &
       &,ZLON,ZLAT,PU9,PV9)
    ENDIF
  ENDIF

  IF (LVERCOR.AND.LADVFW) THEN
    IF (LADVF) THEN
!     * Replace "2 Omega wedge a k" by "2 Omega wedge rs k".
      PU9(KSTART:KPROF,1:NFLEVG)= &
       & PU9(KSTART:KPROF,1:NFLEVG)*ZVCRSSA9(KSTART:KPROF,1:NFLEVG)
      PV9(KSTART:KPROF,1:NFLEVG)= &
       & PV9(KSTART:KPROF,1:NFLEVG)*ZVCRSSA9(KSTART:KPROF,1:NFLEVG)
    ELSE
!     * Replace "2 Omega wedge a k" by "2 Omega wedge (rs-a) k".
      PU9(KSTART:KPROF,1:NFLEVG)= &
       & PU9(KSTART:KPROF,1:NFLEVG)*(ZVCRSSA9(KSTART:KPROF,1:NFLEVG)-_ONE_)
      PV9(KSTART:KPROF,1:NFLEVG)= &
       & PV9(KSTART:KPROF,1:NFLEVG)*(ZVCRSSA9(KSTART:KPROF,1:NFLEVG)-_ONE_)
    ENDIF
  ENDIF

  IF (LLCOMPUTE_OMVAK_O) THEN
!   * Add the content of "pu9,pv9" to "put1,pvt1":
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        ZPP=PQX(JROF,JLEV)*PGNORDM(JROF)-PQY(JROF,JLEV)*PGNORDL(JROF)
        ZQQ=PQY(JROF,JLEV)*PGNORDM(JROF)+PQX(JROF,JLEV)*PGNORDL(JROF)
        PUT1(JROF,JLEV)=PUT1(JROF,JLEV)+ZPP*PU9(JROF,JLEV)+ZQQ*PV9(JROF,JLEV)
        PVT1(JROF,JLEV)=PVT1(JROF,JLEV)-ZQQ*PU9(JROF,JLEV)+ZPP*PV9(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF

!        2.3.3 ADD CORIOLIS TERM AT "F" WHEN NOT DONE IN ROUTINE "LATTEX"

! * Involves the cases of lvercor=.true. when "rs/a" is needed at t+dt.
!   In this case work cannot be done in routine "LATTEX" because
!   at this stage of calculations "rs/a"(t+dt) is not yet available.

  IF (LVERCOR.AND.LADVFW) THEN
    IF (LADVF) THEN
!     * Substract "2 Omega wedge rs k" at F and t+dt to (put1,pvt1)
!       to obtain (U,V)(t+dt) from ((U,V)+2 Omega wedge rs k)(t+dt):
      DO JLEV=1,NFLEVG
        PUT1(KSTART:KPROF,JLEV)=PUT1(KSTART:KPROF,JLEV) &
         & -POMVRL(KSTART:KPROF)*ZVCRSSA1F(KSTART:KPROF,JLEV)
        PVT1(KSTART:KPROF,JLEV)=PVT1(KSTART:KPROF,JLEV) &
         & -POMVRM(KSTART:KPROF)*ZVCRSSA1F(KSTART:KPROF,JLEV)
      ENDDO
    ELSE
!     * Substract "2 Omega wedge (rs-a) k" at F and t+dt to (put1,pvt1)
!       to obtain (U,V)(t+dt) from ((U,V)+2 Omega wedge (rs-a) k)(t+dt):
      DO JLEV=1,NFLEVG
        PUT1(KSTART:KPROF,JLEV)=PUT1(KSTART:KPROF,JLEV) &
         & -POMVRL(KSTART:KPROF)*(ZVCRSSA1F(KSTART:KPROF,JLEV)-_ONE_)
        PVT1(KSTART:KPROF,JLEV)=PVT1(KSTART:KPROF,JLEV) &
         & -POMVRM(KSTART:KPROF)*(ZVCRSSA1F(KSTART:KPROF,JLEV)-_ONE_)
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

!     * compute new origin point:
      DO JLEV=1,NFLEVG
        DO JROF=KSTART,KPROF
!         * old rotation and vector deplacement:
          ZPP=PQX(JROF,JLEV)*PGNORDM(JROF)-PQY(JROF,JLEV)*PGNORDL(JROF)
          ZQQ=PQY(JROF,JLEV)*PGNORDM(JROF)+PQX(JROF,JLEV)*PGNORDL(JROF)
!         * new estimate of trajectory (a/rs)*wind:
!           at this stage (put1,pvt1) contains wind;
!           (puf,pvf) and (zuz9,zvz9) contain (a/rs)*wind.
          IF (LVERCOR) THEN
            ZUT1(JROF,JLEV)=RW2TLFF*_HALF_*&
             &(ZVCASRS1F(JROF,JLEV)*PUT1(JROF,JLEV) + ZUZ9(JROF,JLEV))&
             &+(_ONE_-RW2TLFF)*PUF(JROF,JLEV)
            ZVT1(JROF,JLEV)=RW2TLFF*_HALF_*&
             &(ZVCASRS1F(JROF,JLEV)*PVT1(JROF,JLEV) + ZVZ9(JROF,JLEV))&
             &+(_ONE_-RW2TLFF)*PVF(JROF,JLEV)
          ELSE
            ZUT1(JROF,JLEV)=RW2TLFF*_HALF_*(PUT1(JROF,JLEV) + ZUZ9(JROF,JLEV))&
             &+(_ONE_-RW2TLFF)*PUF(JROF,JLEV)
            ZVT1(JROF,JLEV)=RW2TLFF*_HALF_*(PVT1(JROF,JLEV) + ZVZ9(JROF,JLEV))&
             &+(_ONE_-RW2TLFF)*PVF(JROF,JLEV)
          ENDIF
!         * subtract old estimate of advected Coriolis term:
!           ("2 Omega wedge a k", "2 Omega wedge (rs-a) k"
!           or "2 Omega wedge rs k" evaluated at O
!           according to the value of (LVERCOR,LADVF,LADVFW)). 
          PUT1(JROF,JLEV)=PUT1(JROF,JLEV)&
           &-ZPP*PU9(JROF,JLEV)-ZQQ*PV9(JROF,JLEV)
          PVT1(JROF,JLEV)=PVT1(JROF,JLEV)&
           &+ZQQ*PU9(JROF,JLEV)-ZPP*PV9(JROF,JLEV)
!         * compute the new origin point ON:
          ZTXO=PINDX(JROF)-_TWO_*ZUT1(JROF,JLEV)*ZGMDTX(JROF)
          ZTYO=PINDY(JROF)-_TWO_*ZVT1(JROF,JLEV)*ZGMDTY(JROF)
          ZLON(JROF,JLEV)=ZTXO*ZINEZV(JROF)+PINDX(JROF)*(_ONE_-ZINEZV(JROF))
          ZLAT(JROF,JLEV)=ZTYO*ZINEZV(JROF)+PINDY(JROF)*(_ONE_-ZINEZV(JROF))
          ZTXO=MIN(MAX(ZTXO,ZDLUN),ZDLUX)
          ZTYO=MIN(MAX(ZTYO,ZDGUN),ZDGUX)
          PCOSCO(JROF,JLEV)=ZTXO*ZINEZV(JROF)+PINDX(JROF)*(_ONE_-ZINEZV(JROF))
          PSINCO(JROF,JLEV)=ZTYO*ZINEZV(JROF)+PINDY(JROF)*(_ONE_-ZINEZV(JROF))
        ENDDO
      ENDDO
!     * compute rotation matrix and Coriolis term "2 Omega wedge a k"
!       at the new origin point ON.
      CALL ELARCHE(KPROMA,KSTART,KPROF,NFLEVG &
       &,PGEMU,PGSQM2,PGECLO,PGESLO &
       &,PCOSCO,PSINCO,PQX,PQY,ZLON,ZLAT)
      PU9(KSTART:KPROF,1:NFLEVG)=ZLON(KSTART:KPROF,1:NFLEVG)
      PV9(KSTART:KPROF,1:NFLEVG)=ZLAT(KSTART:KPROF,1:NFLEVG)
      IF (LVERCOR.AND.LADVFW) THEN
        IF (LADVF) THEN
!         * multiply by (rs/a) at O to obtain "(rs/a)_O (2 Omega wedge a k)_ON".
          PU9(KSTART:KPROF,1:NFLEVG)=&
           &PU9(KSTART:KPROF,1:NFLEVG)*ZVCRSSA9(KSTART:KPROF,1:NFLEVG)
          PV9(KSTART:KPROF,1:NFLEVG)=&
           &PV9(KSTART:KPROF,1:NFLEVG)*ZVCRSSA9(KSTART:KPROF,1:NFLEVG)
        ELSE
!         * multiply by (rs/a - 1) at O
!           to obtain "(rs/a - 1)_O (2 Omega wedge a k)_ON".
          PU9(KSTART:KPROF,1:NFLEVG)=&
           &PU9(KSTART:KPROF,1:NFLEVG)*(ZVCRSSA9(KSTART:KPROF,1:NFLEVG)-_ONE_)
          PV9(KSTART:KPROF,1:NFLEVG)=&
           &PV9(KSTART:KPROF,1:NFLEVG)*(ZVCRSSA9(KSTART:KPROF,1:NFLEVG)-_ONE_)
        ENDIF
      ENDIF
!     * add new estimate of advected Coriolis term:
      DO JLEV=1,NFLEVG
        DO JROF=KSTART,KPROF
          ZPP=PQX(JROF,JLEV)*PGNORDM(JROF)-PQY(JROF,JLEV)*PGNORDL(JROF)
          ZQQ=PQY(JROF,JLEV)*PGNORDM(JROF)+PQX(JROF,JLEV)*PGNORDL(JROF)
          PUT1(JROF,JLEV)=PUT1(JROF,JLEV)&
           &+ZPP*PU9(JROF,JLEV)+ZQQ*PV9(JROF,JLEV)
          PVT1(JROF,JLEV)=PVT1(JROF,JLEV)&
           &-ZQQ*PU9(JROF,JLEV)+ZPP*PV9(JROF,JLEV)
        ENDDO
      ENDDO

    ELSE

!     * compute new origin point:
      DO JLEV=1,NFLEVG
        DO JROF=KSTART,KPROF
!         * old rotation and vector deplacement:
          ZPP=PQX(JROF,JLEV)*PGNORDM(JROF)-PQY(JROF,JLEV)*PGNORDL(JROF)
          ZQQ=PQY(JROF,JLEV)*PGNORDM(JROF)+PQX(JROF,JLEV)*PGNORDL(JROF)
          ZPP9=PQX(JROF,JLEV)
          ZQQ9=PQY(JROF,JLEV)
          ZPP1=PGNORDM(JROF)
          ZQQ1=-PGNORDL(JROF)
!         * new estimate of trajectory (a/rs)*wind:
!           at this stage (put1,pvt1) contains wind;
!           (puf,pvf) and (zuz9,zvz9) contain (a/rs)*wind.
          IF (LVERCOR) THEN
            ZUT1(JROF,JLEV)=RW2TLFF*_HALF_*(&
             &ZPP1*ZVCASRS1F(JROF,JLEV)*PUT1(JROF,JLEV)&
             &+ZQQ1*ZVCASRS1F(JROF,JLEV)*PVT1(JROF,JLEV)&
             &+ZPP9*ZUZ9(JROF,JLEV)+ZQQ9*ZVZ9(JROF,JLEV))&
             &+(_ONE_-RW2TLFF)*(ZPP1*PUF(JROF,JLEV)+ZQQ1*PVF(JROF,JLEV))
            ZVT1(JROF,JLEV)=RW2TLFF*_HALF_*(&
             &-ZQQ1*ZVCASRS1F(JROF,JLEV)*PUT1(JROF,JLEV)&
             &+ZPP1*ZVCASRS1F(JROF,JLEV)*PVT1(JROF,JLEV)&
             &-ZQQ9*ZUZ9(JROF,JLEV)+ZPP9*ZVZ9(JROF,JLEV))&
             &+(_ONE_-RW2TLFF)*(-ZQQ1*PUF(JROF,JLEV)+ZPP1*PVF(JROF,JLEV))
          ELSE
            ZUT1(JROF,JLEV)=RW2TLFF*_HALF_*(&
             &ZPP1*PUT1(JROF,JLEV)+ZQQ1*PVT1(JROF,JLEV)&
             &+ZPP9*ZUZ9(JROF,JLEV)+ZQQ9*ZVZ9(JROF,JLEV))&
             &+(_ONE_-RW2TLFF)*(ZPP1*PUF(JROF,JLEV)+ZQQ1*PVF(JROF,JLEV))
            ZVT1(JROF,JLEV)=RW2TLFF*_HALF_*(&
             &-ZQQ1*PUT1(JROF,JLEV)+ZPP1*PVT1(JROF,JLEV)&
             &-ZQQ9*ZUZ9(JROF,JLEV)+ZPP9*ZVZ9(JROF,JLEV))&
             &+(_ONE_-RW2TLFF)*(-ZQQ1*PUF(JROF,JLEV)+ZPP1*PVF(JROF,JLEV))
          ENDIF
!         * subtract old estimate of advected Coriolis term:
!           ("2 Omega wedge a k", "2 Omega wedge (rs-a) k"
!           or "2 Omega wedge rs k" evaluated at O
!           according to the value of (LVERCOR,LADVF,LADVFW)). 
          PUT1(JROF,JLEV)=PUT1(JROF,JLEV)&
           &-ZPP*PU9(JROF,JLEV)-ZQQ*PV9(JROF,JLEV)
          PVT1(JROF,JLEV)=PVT1(JROF,JLEV)&
           &+ZQQ*PU9(JROF,JLEV)-ZPP*PV9(JROF,JLEV)
!         * compute the new origin point ON:
          ZPHI=_HALF_*RTDT*SQRT(ZUT1(JROF,JLEV)*ZUT1(JROF,JLEV)&
           &+ZVT1(JROF,JLEV)*ZVT1(JROF,JLEV))/RA
          ZCOPHI=_ONE_-_HALF_*ZPHI*ZPHI
          ZSINX=ZCOPHI*RTDT*(_ONE_-ZPHI*ZPHI/6.0_JPRB)/RA
          PSINLA(JROF,JLEV)=PGEMU(JROF)*(_TWO_*ZCOPHI*ZCOPHI-_ONE_)&
           &-ZVT1(JROF,JLEV)*PGSQM2(JROF)*ZSINX
          PCOSCO(JROF,JLEV)=PGSQM2(JROF)*(_TWO_*ZCOPHI*ZCOPHI-_ONE_)&
           &+ZVT1(JROF,JLEV)*PGEMU(JROF)*ZSINX
          PSINCO(JROF,JLEV)=-ZUT1(JROF,JLEV)*ZSINX
          PCOPHI(JROF,JLEV)=_TWO_*ZCOPHI*ZCOPHI-_ONE_
        ENDDO
      ENDDO
!     * compute rotation matrix and Coriolis term "2 Omega wedge a k"
!        at the new origin point ON.
      CALL LARCHE(KPROMA,KSTART,KPROF,NFLEVG,NSTTYP,ZDSTRET &
       &,RC2M1,RC2P1,RPI,ZDEPI,RLOCEN,RMUCEN &
       &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
       &,PCOSCO,PSINCO,PSINLA,PCOPHI,1,ZLON,ZLAT,PQX,PQY)
      CALL LACONE(KPROMA,KSTART,KPROF,NFLEVG,NSTTYP &
       &,ROMEGA,ZDSTRET,RC2M1,RC2P1,RMUCEN,RA,RPI &
       &,ZLON,ZLAT,PU9,PV9)
      IF (LVERCOR.AND.LADVFW) THEN
        IF (LADVF) THEN
!         * multiply by (rs/a) at O to obtain "(rs/a)_O (2 Omega wedge a k)_ON".
          PU9(KSTART:KPROF,1:NFLEVG)=&
           &PU9(KSTART:KPROF,1:NFLEVG)*ZVCRSSA9(KSTART:KPROF,1:NFLEVG)
          PV9(KSTART:KPROF,1:NFLEVG)=&
           &PV9(KSTART:KPROF,1:NFLEVG)*ZVCRSSA9(KSTART:KPROF,1:NFLEVG)
        ELSE
!         * multiply by (rs/a - 1) at O
!           to obtain "(rs/a - 1)_O (2 Omega wedge a k)_ON".
          PU9(KSTART:KPROF,1:NFLEVG)=&
           &PU9(KSTART:KPROF,1:NFLEVG)*(ZVCRSSA9(KSTART:KPROF,1:NFLEVG)-_ONE_)
          PV9(KSTART:KPROF,1:NFLEVG)=&
           &PV9(KSTART:KPROF,1:NFLEVG)*(ZVCRSSA9(KSTART:KPROF,1:NFLEVG)-_ONE_)
        ENDIF
      ENDIF
!     * add new estimate of advected Coriolis term:
      DO JLEV=1,NFLEVG
        DO JROF=KSTART,KPROF
          ZPP=PQX(JROF,JLEV)*PGNORDM(JROF)-PQY(JROF,JLEV)*PGNORDL(JROF)
          ZQQ=PQY(JROF,JLEV)*PGNORDM(JROF)+PQX(JROF,JLEV)*PGNORDL(JROF)
          PUT1(JROF,JLEV)=PUT1(JROF,JLEV)&
           &+ZPP*PU9(JROF,JLEV)+ZQQ*PV9(JROF,JLEV)
          PVT1(JROF,JLEV)=PVT1(JROF,JLEV)&
           &-ZQQ*PU9(JROF,JLEV)+ZPP*PV9(JROF,JLEV)
        ENDDO
      ENDDO

    ENDIF

  ENDIF

!        2.3.5 CONVERT "gw" TOWARDS "d-hat"
!              and the corresponding SI term WHEN REQUIRED:

  IF(LNHDYN.AND.LGWADV) THEN

    ! * allocate arrays for storing rssavnabla(orog)=M*vnabla'(orog).
    ALLOCATE(ZOROGL_SR(KPROMA)) 
    ALLOCATE(ZOROGM_SR(KPROMA)) 
    ZOROGL_SR(KSTART:KPROF)=PGM(KSTART:KPROF)*POROGL_RE(KSTART:KPROF)
    ZOROGM_SR(KSTART:KPROF)=PGM(KSTART:KPROF)*POROGM_RE(KSTART:KPROF)

    ! * allocate ZSVDT1 and ZD3Y1.
    ALLOCATE (ZSVDT1(KPROMA,NFLEVG))
    IF (NVDVAR == 4) ALLOCATE (ZD3Y1(KPROMA,NFLEVG))

    ! * "gw(surf) is assumed to be equal to vecV(l=L)*gradorog
    !   (case LVSLWBC=F). Case LVSLWBC=T is not yet coded.
    DO JLEV=1,NFLEVG
      PVWVT1(KSTART:KPROF,NFLEVG)=&
       & PUT1(KSTART:KPROF,NFLEVG)*ZOROGL_SR(KSTART:KPROF)&
       &+PVT1(KSTART:KPROF,NFLEVG)*ZOROGM_SR(KSTART:KPROF)
    ENDDO

    ! * here, futur call to GNHY to compute term "Y" at t+dt;
    !   only for case nvdvar == 4;
    !   result stored in array ZD3Y1.

    ! * "gw" -> "d".
    !   Not yet coded for NVDVAR==4 (this case requires the
    !   computation of term "Y" at "t+dt" stored in ZD3Y1).
    CALL GNHGW2SVD( &
     ! --- INPUT ------------------------------------
     & KSTART,KPROF &
     &,PSPT1,PTT1,PSPDT1,ZD3Y1,PVWVT1 &
     ! --- OUTPUT -----------------------------------
     &,ZSVDT1)

    ! * Transfer ZSVDT1 into PVWVT1.
    PVWVT1(KSTART:KPROF,1:NFLEVG)=ZSVDT1(KSTART:KPROF,1:NFLEVG)

    ! * Convert the SI term:
    !   Currently coded for NVDVAR=0 only.
    !   Has to be moved in a new routine GNH_GWSI_2_SVDSI
    !    when coding the other cases.
    DO JLEV=1,NFLEVG
      PVWVSI(KSTART:KPROF,JLEV)=&
       &(PVWVSI(KSTART:KPROF,JLEV-1)-PVWVSI(KSTART:KPROF,JLEV))/SIDPHI(JLEV)
    ENDDO

    ! * Put zero in PVWVT1(jlev=0) and PVWVSI(jlev=0).
    !   (this part of these arrays is normally useless from now on
    !   if the code is well coded).
    PVWVT1(KSTART:KPROF,0)=_ZERO_
    PVWVSI(KSTART:KPROF,0)=_ZERO_

    ! * deallocate arrays (zorogl_sr,zorogm_sr,zsvdt1,zd3y1).
    DEALLOCATE(ZOROGL_SR) 
    DEALLOCATE(ZOROGM_SR) 
    DEALLOCATE(ZSVDT1)
    IF (ALLOCATED (ZD3Y1)) DEALLOCATE(ZD3Y1)

  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       3.    INTERPOLATIONS AT THE ORIGIN POINT AND UPDATE EQNS RHS
!              FOR CASE LFULLIMP_A2=.TRUE.
!              ------------------------------------------------------

IF (LFULLIMP_A2) THEN

!        3.1   INTERPOLATIONS.

  CALL LAINOR(CDCONF,LDFULLIMP &
   &,KASLB1,KPROMA,KPROMVC &
   &,KSTART,KPROF,NFLEVG,KFLDN,KFLDX &
   &,IHVIO,LHVSV,LHVO3,LFINDVSEP,LLADJO &
   &,LVERCOR,LADVFW &
   &,NFPASS,KBUF &
   &,NVLAG,NWLAG,NTLAG,NSVDLAG,NSPDLAG &
   &,LRPLANE,LNHDYN &
   &,LQMW,LQMHW,LQMT,LQMHT,LQMP,LQMHP,LQMQ,LQMHQ &
   &,LQMV,LQMHV,LQMVD,LQMHVD,LQMPD,LQMHPD &
   &,LDSLPHY,LLADVO3,LLADVL,LLADVI,LLADVA,LL2TLFFO &
   &,PURL9,PVRL9 &
   &,PUL9,PVL9,PUL0,PVL0,PTL9,PTL0,PQL9 &
   &,PO3L9,PLL9,PIL9,PAL9,PSVL9,PCL9,PX9 &
   &,PVWVL9,PVWVL0,PSPDL9,PSPDL0,PYL9 &
   !-------- PC_NOTR arrays (jv, 03/2002) ---
   &,PCUL9  , PCVL9  ,PCTL9  &
   &,PCSPDL9, PCVWVL9,PCSPL9 &
   !-----------------------------------------
   &,PVCRSSAL9 &
   &,PULP9,PVLP9,PTLP9,PQLP9,PO3LP9,PLLP9,PILP9,PALP9 &
   &,NSTTYP,ZDSTRET,RC2M1,RC2P1,RPI,ZDEPI &
   &,RLOCEN,RMUCEN &
   &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
   &,PCOSCO,PSINCO,PSINLA,PCOPHI &
   &,KL0,KLH0,PDLO &
   &,PDLAT,PCLA,KLEV,PDVER,PVINTW,PVDERW,PHVW &
   &,KVSEPC,KVSEPL &
   &,ZLON,ZLAT &
   &,PQX,PQY &
   &,PDP9,PU9,PV9,PT9,PQ9 &
   &,PO39,PL9,PI9,PA9,ZSV9,PC9,ZVWV9,ZSPD9,ZY9 &
   !-------- PC_NOTR arrays (jv, 03/2002) ---
   &,ZCU9  , ZCV9  ,ZCT9 &
   &,ZCSPD9, ZCVWV9,ZCSP9 &
   !-----------------------------------------
   &,ZVCRSSA9 &
   &,ZUZ9,ZVZ9 &
   &,ZUP9,ZVP9,ZTP9,ZQP9,PO3P9,ZLP9,ZIP9,ZAP9 &
   &,'LAINOR')

!*       3.2   ADD QUANTITIES INTERPOLATED AT THE ORIGIN POINT TO EQNS RHS.

  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      ZQ(JROF,JLEV)=PQT1(JROF,JLEV)
    ENDDO
  ENDDO
  
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      ZPP=PQX(JROF,JLEV)*PGNORDM(JROF)-PQY(JROF,JLEV)*PGNORDL(JROF)
      ZQQ=PQY(JROF,JLEV)*PGNORDM(JROF)+PQX(JROF,JLEV)*PGNORDL(JROF)
      PUT1(JROF,JLEV)=PUT1(JROF,JLEV)+ &
       &(_ONE_-BCOR)*TSPHY*(ZPP*ZUP9(JROF,JLEV)+ZQQ*ZVP9(JROF,JLEV))
      PVT1(JROF,JLEV)=PVT1(JROF,JLEV)+ &
       &(_ONE_-BCOR)*TSPHY*(-ZQQ*ZUP9(JROF,JLEV)+ZPP*ZVP9(JROF,JLEV))
      PTT1(JROF,JLEV)=PTT1(JROF,JLEV)+(_ONE_-BCOR)*TSPHY*ZTP9(JROF,JLEV)
      PQT1(JROF,JLEV)=PQT1(JROF,JLEV)+(_ONE_-BCOR)*TSPHY*ZQP9(JROF,JLEV)
      PLT1(JROF,JLEV)=PLT1(JROF,JLEV)+(_ONE_-BCOR)*TSPHY*ZLP9(JROF,JLEV)
      PIT1(JROF,JLEV)=PIT1(JROF,JLEV)+(_ONE_-BCOR)*TSPHY*ZIP9(JROF,JLEV)
      PAT1(JROF,JLEV)=PAT1(JROF,JLEV)+(_ONE_-BCOR)*TSPHY*ZAP9(JROF,JLEV)
    ENDDO
  ENDDO
  
  CALL Q_FIX(KSTART,KPROF,PQT1,ZQ,PSPT1)

ENDIF

!     ------------------------------------------------------------------

!*       4.    DEALLOCATIONS
!              -------------

IF( LDSLPHY ) THEN
  IF( ALLOCATED(ZUP9) ) DEALLOCATE(ZUP9)
  IF( ALLOCATED(ZVP9) ) DEALLOCATE(ZVP9)
ENDIF

IF( LFULLIMP_A2 ) THEN
  IF( ALLOCATED(ZUP9) ) DEALLOCATE(ZUP9)
  IF( ALLOCATED(ZVP9) ) DEALLOCATE(ZVP9)
  IF( ALLOCATED(ZTP9) ) DEALLOCATE(ZTP9)
  IF( ALLOCATED(ZQP9) ) DEALLOCATE(ZQP9)
  IF( ALLOCATED(ZLP9) ) DEALLOCATE(ZLP9)
  IF( ALLOCATED(ZIP9) ) DEALLOCATE(ZIP9)
  IF( ALLOCATED(ZAP9) ) DEALLOCATE(ZAP9)
  IF( ALLOCATED(ZQ) ) DEALLOCATE(ZQ)
ENDIF

IF( LLFULLIMP) THEN
  IF( ALLOCATED(ZUP9) ) DEALLOCATE(ZUP9)
  IF( ALLOCATED(ZVP9) ) DEALLOCATE(ZVP9)
ENDIF

IF(LNHDYN) THEN
  IF (ALLOCATED (ZVWV9)) DEALLOCATE (ZVWV9)
  IF (ALLOCATED (ZSVDAUX9)) DEALLOCATE (ZSVDAUX9)
  IF (ALLOCATED (ZSPD9)) DEALLOCATE (ZSPD9)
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

RETURN
END SUBROUTINE LAPINEB
